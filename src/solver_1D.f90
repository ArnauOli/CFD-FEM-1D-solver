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
    ! parameters will be set. Gamma will be considered 1.4 throught the entire solver. 


    ! =======================================================================================
    ! DECLARATION OF VARIABLES: 

    TYPE(SimConfig) :: cfg

    DOUBLE PRECISION, ALLOCATABLE :: mesh(:), U(:,:), Flux(:, :), &
    rho(:), vel(:), p(:), shock_sens(:), force_loc(:), E_vector(:), disp(:), &
    i_mesh(:), new_sizes(:), size_change(:)


    DOUBLE PRECISION :: dt, x_start, x_end, x_disc, rho_L, rho_R, rho_u_L, &
     rho_u_R, rho_E_L, rho_E_R, thr, Fdamp_fact, E_min, E_max, time

    INTEGER :: n_elements, n_nodes, ite
    INTEGER, ALLOCATABLE :: M(:, :)

    ! ======================================================================================
    ! Read the configuration from the JSON file: 
    CALL read_config("config.json", cfg)

    !We set upp all the parameters acording to the json file:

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

    ! Manualy before the loop: 
    ite = 1
    time = 0.0D0





    ALLOCATE(mesh(n_nodes), M(n_nodes, n_nodes), rho(n_nodes), vel(n_nodes), p(n_nodes))
    ALLOCATE(i_mesh(n_nodes))
    
    ! We generate the mesh
    CALL linspace(x_start, x_end, n_elements, mesh)
    i_mesh = mesh

    ! We get the mass matrix of the system
    CALL get_M(n_nodes, M)

    ! We initialize the problem
    CALL set_initial_U(rho_L, rho_R, rho_u_L, rho_u_R, rho_E_L, rho_E_R, n_nodes, x_start, x_end, x_disc, mesh, U)

    ! We get the primitive variables
    CALL get_primitives(U, rho, vel, p)

    ! We calculate the shock location and forces on each node
    CALL force_vector(U, n_nodes, thr, force_loc, Fdamp_fact)

    ! We set the E of each element
    CALL set_E(n_nodes, force_loc, fdamp_fact, E_min, E_max, E_vector)

    ! We find the displacement for each vector
    CALL find_displacement(force_loc, n_nodes, E_vector, disp)

    ! We apply the displacements and obtain some info: 
    CALL apply_displacements(mesh, i_mesh, n_nodes, disp, size_change, new_sizes)

    ! We save the results: 
    CALL save_snapshot_txt(time, ite, mesh, rho, vel, p, size_change, E_vector, force_loc, n_nodes)



    
    

    
    

    
END PROGRAM solver_1D

    

