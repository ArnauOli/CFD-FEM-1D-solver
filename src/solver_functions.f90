MODULE solver_functions
    USE utils
    IMPLICIT NONE
    
    ! This module contains all subroutines related to the dynamic mesh shock tube solver. Each subroutine
    ! is capable of solving both static and dynamic mesh problems: 

        ! 1. get_M: Returns the mass matrix of the problem

        ! 2. get_dt: Returns the time step needed at each iteration

        ! 3. set_initial_U: Generates the matrix U with the initial conditions
CONTAINS
    !---------- MASS MATRIX: -------------------------------------------------------------------
        SUBROUTINE get_M(n_nodes, M)
            ! This function returns a M matrix of dimensions n_nodes x n_nodes and with shape: 
            
            ! [ 2 1 0 0 ...
            ! 1 4 1 0 ...
            ! 0 1 4 1 ...
            ! 0 0 1 4 ...]

            ! In/out variables:             
            INTEGER, INTENT(IN) :: n_nodes
            INTEGER, INTENT(OUT) :: M(n_nodes , n_nodes)


            ! Local variables: 
            INTEGER :: i

            ! Start of the function: 
            M = 0
            
            DO i= 1, n_nodes - 1
                M(i,i) = M(i,i) + 2
                M(i + 1, i + 1) = M(i + 1, i + 1) + 2
                M(i+1, i) = M(i+1, i) + 1
                M(i, i+1) = M(i, i+1) + 1
            END DO
            M = M * 1/3

        END SUBROUTINE get_M
    
    
    !--------------------- GET DT ----------------------------------------------------------
    !(Works for both static and dynamic mesh)

    SUBROUTINE get_dt(U, mesh, dt, CFL, Umesh)

        ! In / out variables: 
        DOUBLE PRECISION, INTENT(OUT) :: dt
        DOUBLE PRECISION, INTENT(IN)  :: U(:,:), mesh(:), Umesh(:), CFL

        ! Variables locals: 
        DOUBLE PRECISION, ALLOCATABLE :: cell_dt(:), rho(:), vel(:), p(:)
        DOUBLE PRECISION :: csound1, csound2, avgc, avgvel, avgUmesh, cell_size
        INTEGER :: mesh_nodes, i

        CALL get_primitives(U, rho, vel, p)

        mesh_nodes = SIZE(mesh)
        ALLOCATE(cell_dt(mesh_nodes - 1))

        DO i = 1, mesh_nodes - 1
            cell_size = mesh(i+1) - mesh(i)
            csound1   = SQRT(1.4D0 * p(i)   / rho(i))
            csound2   = SQRT(1.4D0 * p(i+1) / rho(i+1))
            avgc      = (csound1 + csound2) / 2.0D0
            avgvel    = (vel(i)  + vel(i+1)) / 2.0D0
            avgUmesh  = (Umesh(i) + Umesh(i+1)) / 2.0D0

            cell_dt(i) = (CFL * cell_size) / (ABS(avgvel - avgUmesh) + avgc)
        END DO

        dt = MINVAL(cell_dt)

        DEALLOCATE(cell_dt, rho, vel, p)

    END SUBROUTINE get_dt

    !--------------------- INITIAL CONDITIONS ----------------------------------------------
    SUBROUTINE set_initial_U(rho_i1, rho_i2, rho_u_i1, rho_u_i2, rho_E_i1, rho_E_i2, n_nodes, x_start, x_end, x_disc, mesh, U)
        ! Declaration of in/out variables: 
        DOUBLE PRECISION, INTENT(IN) :: rho_i1, rho_u_i1, rho_E_i1, rho_i2, rho_u_i2, rho_E_i2,  x_start, x_end, x_disc, mesh(:)
        INTEGER, INTENT(IN) :: n_nodes
        DOUBLE PRECISION, ALLOCATABLE, INTENT(OUT) :: U(:,:)

        ! Local variables
        INTEGER :: pos_prev_disc

        

        ALLOCATE(U(3, n_nodes))
        
        pos_prev_disc = count(mesh < x_disc)

    

        if (x_disc > x_start) then

            ! Before the discontinuity: 
            U(1, 1:pos_prev_disc) = rho_i1
            U(2, 1:pos_prev_disc) = rho_u_i1
            U(3, 1:pos_prev_disc) = rho_E_i1
        
        elseif ( x_disc < x_start) then

            PRINT *, "Disconinuity outside the domain"

        end if
    

        if (x_disc < x_end) then

            ! After the discontinuity: 
            U(1, pos_prev_disc + 1:) = rho_i2
            U(2, pos_prev_disc + 1:) = rho_u_i2
            U(3, pos_prev_disc + 1:) = rho_E_i2

        elseif (x_disc > x_end) then

            PRINT *, "Disconinuity outside the domain"
        
        end if



    END SUBROUTINE set_initial_U



    


END MODULE solver_functions
            