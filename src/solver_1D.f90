PROGRAM solver_1D
    USE utils
    USE config
    USE solver_functions
    USE elastic_solver

    IMPLICIT NONE

    !-----------------------------------------------------------------------------------------
    !                        WELCOME TO ARNAU'S SHOCK TUBE SOLVER:
    !----------------------------------------------------------------------------------------
    ! In this file the mesh size, discontinuity location and values and other customizable
    ! parameters will be set. Gamma will be considered 1.4 throught the entire solver. (Hard coded)
    ! (I think gamma only appears in get primitive variables and matrix A)

    ! =======================================================================================
    ! DECLARATION OF VARIABLES: 

    TYPE(SimConfig) :: cfg

    DOUBLE PRECISION, ALLOCATABLE :: mesh(:), U(:,:), Flux_local(:, :), &
    rho(:), vel(:), p(:), E(:), shock_sens(:), force_loc(:), E_vector(:), &
    i_mesh(:), new_sizes(:), size_change(:), Umesh(:), Jacobian(:), &
    integral1_results(:, :), integral2_results(:,:), disp(:), M(:,:), RHS(:,:), b(:,:), &
    a(:,:), M_old(:,:), U_new(:,:), b_vec(:), old_sizes(:)

    INTEGER, ALLOCATABLE :: IPIV(:)


    DOUBLE PRECISION :: dt, x_start, x_end, x_disc, rho_L, rho_R, rho_u_L, &
     rho_u_R, rho_E_L, rho_E_R, thr, Fdamp_fact, E_min, E_max, time, CFL, t_final, E_max1, Fdamp_fact1

    INTEGER :: n_elements, n_nodes, ite, k, INFO
    

    ! =========================================================================================================================
    ! DATA READ FROM THE JSON FILE: 

    CALL read_config("config.json", cfg)


    ! Mesh info parameters: 
    n_elements = cfg%n_elements
    n_nodes = n_elements + 1
    x_start = cfg%x_start
    x_end = cfg%x_end

    ! Initial conditions: 
    x_disc = cfg%x_disc
    rho_L = cfg%rho_L
    rho_R = cfg%rho_R
    rho_u_L = cfg%rho_u_L
    rho_u_R = cfg%rho_u_R
    rho_E_L = cfg%rho_E_L
    rho_E_R = cfg%rho_E_R
    thr = cfg%thr
    Fdamp_fact = cfg%f_damp_fact
    E_min = cfg%min_stifness    
    E_max = cfg%max_stifness

    ! Numerics parameters: 
    CFL = cfg%CFL
    t_final = cfg%t_final

    ! Manualy before the loop: 
    

    ! ===========================================================================================================================
    ! ALLOCATION OF THE DECLARED VARIABLES: 


    ALLOCATE(mesh(n_nodes), M(n_nodes, n_nodes), rho(n_nodes), vel(n_nodes), p(n_nodes), E(n_nodes))
    ALLOCATE(i_mesh(n_nodes), Umesh(n_nodes), Jacobian(n_elements), integral1_results(3, n_nodes))
    ALLOCATE(Flux_local(3,1), integral2_results(3,n_nodes), disp(n_nodes), RHS(3, n_nodes), b(3,n_nodes), a(n_nodes,n_nodes))
    ALLOCATE(M_old(n_nodes, n_nodes), U_new(3, n_nodes), IPIV(n_nodes), b_vec(n_nodes))
    ALLOCATE(E_vector(n_nodes - 1))
    ALLOCATE(force_loc(n_nodes))
    ALLOCATE(shock_sens(n_nodes))
    ALLOCATE(size_change(n_nodes - 1))
    ALLOCATE(old_sizes(n_nodes - 1), new_sizes(n_nodes - 1))
    ! ===========================================================================================================================
    ! INITIAL VARIABLES AND CONDITIONALS BEFORE SOLVING ANY PROBLEM: 

    ! Initial variables
    ite = 0.D0
    time = 0.0D0
    Umesh = 0.0D0
    Jacobian = (x_end - x_start)/(n_elements*2)
    PRINT *, "J: ", Jacobian
    disp = 0
    E_vector = E_min
    force_loc = 0.0D0
    shock_sens = 0.0D0
    size_change = 0.0D0
    old_sizes = 0.0D0
    E_max1 = E_max
    Fdamp_fact1 = Fdamp_fact
    ! We generate the mesh
    CALL linspace(x_start, x_end, n_elements, mesh)
    i_mesh = mesh

    ! INITIAL CONDITIONS
    CALL set_initial_U(rho_L, rho_R, rho_u_L, rho_u_R, rho_E_L, rho_E_R, n_nodes, x_start, x_end, x_disc, mesh, U)

    CALL get_primitives(U, rho, vel, p, E)

    CALL save_snapshot_txt(time, ite, mesh, rho, vel, p, size_change, E_vector, force_loc, n_nodes)

    ! ===========================================================================================================================
    ! START OF THE SOLVER: SOLVING THE FIRST ITERATION BEFORE THE TIME LOOP: 
    ite = ite + 1

    CALL get_M(n_nodes, M, Jacobian)

    CALL get_dt(U, mesh, dt, CFL, Umesh)

    CALL get_primitives(U, rho, vel, p, E)

    

    ! We solve the system for the first iteration with a static mesh. To do that, we calculate RHS: 
    CALL solve_integral1(U, Umesh, n_nodes, vel, integral1_results)
    CALL solve_integral2(U, Umesh, n_nodes, vel, E, integral2_results, Jacobian)

    RHS = integral1_results - dt/2.0d0*integral2_results
    RHS(2, 1) = RHS(2,1) + 1.0D0
    RHS(2, n_nodes) = RHS(2, n_nodes) - 0.1D0    
    
    
    DO k = 1, 3
        b(k,:) = (1.0D0/dt) * MATMUL(M, U(k,:)) + RHS(k,:)
    END DO

    

    ! We solve the system: 
    DO k = 1, 3

        b_vec = b(k,:)
        a = (1.0D0/dt) * M
        IPIV = 0

        CALL DGESV(n_nodes, 1, A, n_nodes, IPIV, b_vec, n_nodes, INFO)

        U_new(k,:) = b_vec

    END DO

    ! We apply the boundary condition: 
    ! U_new(2, 1) = U_new(2, 1) + 1.0D0

    ! U_new(2, n_nodes) = U_new(2, n_nodes) - 1.0D0

    U = U_new

    CALL get_primitives(U, rho, vel, p, E)

    time = time + dt
    CALL save_snapshot_txt(time, ite, mesh, rho, vel, p, size_change, E_vector, force_loc, n_nodes)

    DO WHILE (time < 0.2)

        ite = ite + 1

        ! We calculate the shock location and forces on each node
        CALL force_vector(U, n_nodes, thr, force_loc, Fdamp_fact, shock_sens, Fdamp_fact1)

        ! We set the E of each element
        CALL set_E(n_nodes, force_loc, fdamp_fact, E_min, E_max, E_vector, E_max1)

        ! We find the displacement for each vector
        CALL find_displacement(force_loc, n_nodes, E_vector, disp)
        disp = 0

        ! We apply the displacements and obtain some info: 
        CALL apply_displacements(mesh, i_mesh, n_nodes, disp, size_change, new_sizes, old_sizes)
        
        ! We calculate the mesh velocity
        CALL get_m_velocity(disp, dt, n_nodes, Umesh)

        ! We calculate the new dt
        CALL get_dt(U, mesh, dt, CFL, Umesh)

        ! We update the Jacobian: 
        CALL update_Jacobian(Jacobian, Umesh, dt)

        !And now the Mass matrix: 
        M_old = M
        CALL get_M(n_nodes, M, Jacobian)

        ! Now we can solve the system:

        CALL solve_integral1(U, Umesh, n_nodes, vel, integral1_results)
        CALL solve_integral2(U, Umesh, n_nodes, vel, E, integral2_results, Jacobian)

         
        RHS = integral1_results - dt/2.0d0*integral2_results 
        RHS(2, 1) = RHS(2,1) + 1.0D0
        RHS(2, n_nodes) = RHS(2, n_nodes) - 0.1D0
        
        DO k = 1, 3
            b(k,:) = (1.0D0/dt) * MATMUL(M_old, U(k,:)) + RHS(k,:)
        END DO

        ! We solve the system: 
        DO k = 1, 3
            IPIV = 0
            a = (1.0D0/dt) * M
            b_vec = b(k,:)

            CALL DGESV(n_nodes, 1, A, n_nodes, IPIV, b_vec, n_nodes, INFO)

            U_new(k,:) = b_vec

        END DO

        ! U_new(2, 1) = U_new(2, 1) + 1.0D0

        ! U_new(2, n_nodes) = U_new(2, n_nodes) - 1.0D0
        U = U_new

        CALL get_primitives(U, rho, vel, p, E)

        PRINT *, "ITE ", ite, "FINISHED"

        time = time + dt



        CALL save_snapshot_txt(time, ite, mesh, rho, vel, p, size_change, E_vector, force_loc, n_nodes)

    END DO






    


    
    

    
    

    
END PROGRAM solver_1D

    

