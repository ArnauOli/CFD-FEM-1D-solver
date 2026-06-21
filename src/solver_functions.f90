MODULE solver_functions
    USE utils
    IMPLICIT NONE
    
    ! This module contains all subroutines related to the dynamic mesh shock tube solver. Each subroutine
    ! is capable of solving both static and dynamic mesh problems: 

        ! 1. get_M: Returns the mass matrix of the problem

        ! 2. get_dt: Returns the time step needed at each iteration

        ! 3. set_initial_U: Generates the matrix U with the initial conditions

        ! 4. Update Jacobian: Using the GCL, we calculate the new Jacobian for each node. 

        ! 5. Get Flux: Returns the flux that a given set of primitve values give. 

        ! 6. Solve integral 1: We solve the integral dW/dphi*(F-vU)*J*dphi inside of an element domain. It is the first
        ! order integral of the Taylor-Galerkin aproximation. Different approach for compression areas and the rest 
        ! of the flow. 


CONTAINS
    !---------- MASS MATRIX: -------------------------------------------------------------------
    SUBROUTINE get_M(n_nodes, M, Jacobian)
        ! This function returns a M matrix of dimensions n_nodes x n_nodes and with shape: 
        
        ! [ 2 1 0 0 ...
        ! 1 4 1 0 ...
        ! 0 1 4 1 ...
        ! 0 0 1 4 ...]

        ! In/out variables:             
        INTEGER, INTENT(IN) :: n_nodes
        DOUBLE PRECISION, INTENT(IN) :: Jacobian(:)
        DOUBLE PRECISION, INTENT(OUT) :: M(n_nodes , n_nodes)


        ! Local variables: 
        INTEGER :: i

        ! Start of the function: 
        M = 0.0D0
        
        DO i = 1, n_nodes - 1
            M(i,i)       = M(i,i)       + Jacobian(i) * 2.0D0/3.0D0
            M(i+1,i+1)   = M(i+1,i+1)   + Jacobian(i) * 2.0D0/3.0D0
            M(i+1,i)     = M(i+1,i)     + Jacobian(i) * 1.0D0/3.0D0
            M(i,i+1)     = M(i,i+1)     + Jacobian(i) * 1.0D0/3.0D0
        END DO

    END SUBROUTINE get_M
    
    
    !--------------------- GET DT ----------------------------------------------------------
    !(Works for both static and dynamic mesh)

    SUBROUTINE get_dt(U, mesh, dt, CFL, Umesh)

        ! In / out variables: 
        DOUBLE PRECISION, INTENT(OUT) :: dt
        DOUBLE PRECISION, INTENT(IN)  :: U(:,:), mesh(:), Umesh(:), CFL

        ! Variables locals: 
        DOUBLE PRECISION, ALLOCATABLE :: cell_dt(:), rho(:), vel(:), p(:), E(:)
        DOUBLE PRECISION :: csound1, csound2, avgc, avgvel, avgUmesh, cell_size
        INTEGER :: mesh_nodes, i

        

        mesh_nodes = SIZE(mesh)
        ALLOCATE(cell_dt(mesh_nodes - 1), rho(mesh_nodes), vel(mesh_nodes), p(mesh_nodes), E(mesh_nodes))
        CALL get_primitives(U, rho, vel, p, E)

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

        

    END SUBROUTINE get_dt

    !--------------------- INITIAL CONDITIONS ----------------------------------------------
    SUBROUTINE set_initial_U(rho_i1, rho_i2, rho_u_i1, rho_u_i2, rho_E_i1, rho_E_i2, n_nodes, x_start, x_end, x_disc, mesh, U)
        ! Declaration of in/out variables: 
        DOUBLE PRECISION, INTENT(IN) :: rho_i1, rho_u_i1, rho_E_i1, rho_i2, rho_u_i2, rho_E_i2,  x_start, x_end, x_disc, mesh(:)
        INTEGER, INTENT(IN) :: n_nodes
        DOUBLE PRECISION, ALLOCATABLE, INTENT(OUT) :: U(:,:)

        ! Local variables
        INTEGER :: pos_prev_disc

        ! U shape: 3 rows, n columns: 
        ! [rho1,      rho2,      rho3,      ...]
        ! [rho1*vel1, rho2*vel2, rho3*vel3, ...]
        ! [rho1*E1,   rho2*E2,   rho3*E3,   ...]

        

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

    !--------------------------- UPDATE JACOBIAN -------------------------------------------------------------------------------

    SUBROUTINE update_Jacobian(Jacobian, Umesh, dt)
        !In/out variables: 
        DOUBLE PRECISION, INTENT(INOUT) :: Jacobian(:)
        DOUBLE PRECISION, INTENT(IN) :: Umesh(:), dt
        
        ! Local variables: 
        INTEGER :: i

        DO i = 1, SIZE(Jacobian)
            Jacobian(i) = Jacobian(i) + dt*(Umesh(i+1) - Umesh(i))/2

        END DO
    END SUBROUTINE update_Jacobian

    ! ------------------------ GET FLUX ----------------------------------------------------------------------------------------
    SUBROUTINE getFlux(Flux, U_point)
        ! ATENTION: THIS CALCULATES THE FLUX AT A GIVEN POINT, NOT THE ENTIRE FLOW DOMAIN
        !In/out variables: 
        DOUBLE PRECISION, INTENT(IN) :: U_point(3,1)
        DOUBLE PRECISION, INTENT(INOUT) :: Flux(3,1)

        ! Local variables: 
        ! Get primitves expects vectors, so we need to create this variables as such: 
        DOUBLE PRECISION :: rho(1), vel(1), E(1), p(1)

        CALL get_primitives(U_point, rho, vel, p, E)

        Flux(1, 1) = rho(1) * vel(1)
        Flux(2, 1) = rho(1) * vel(1) * vel(1) + p(1)
        Flux(3, 1) = (rho(1)*E(1) + p(1)) * vel(1)


        
    END SUBROUTINE getFlux

    ! --------------------------- SOLVE INTEGRAL 1 -------------------------------------------------------------------------------

    SUBROUTINE solve_integral1(U, Umesh, n_nodes, vel, integral1_value)

        ! In/out variables: 
        DOUBLE PRECISION, INTENT(IN) :: U(:, :), Umesh(:), vel(:)
        DOUBLE PRECISION, INTENT(INOUT) :: integral1_value(:, :)
        INTEGER, INTENT(IN) :: n_nodes
        
        ! Local variables
        INTEGER :: i
        DOUBLE PRECISION :: Flux1(3, 1), Flux2(3, 1), n0, n1, Umesh1, Umesh2, U1(3,1), U2(3,1), rho(1), E(1), p(1)
    
        ! To calculate the Guass quadrature, we will need the following values: 
        n0 = (1 - (1/SQRT(3.0D0)))/2.0D0
        n1 = (1 + (1/SQRT(3.0D0)))/2.0D0
        integral1_value = 0.0D0

        DO i = 1, n_nodes - 1
        
            ! First we check if it is a compression area: 
            
            IF (vel(i+1)- vel(i) < 0.0D0) THEN 

                ! Since we are inside a compression area, we will solve the integral using a simple average: 
                !First we obtain the flux at the nodes: 

                CALL getFlux(Flux1, U(:,i))
                CALL getFlux(Flux2, U(:,i+1))

                ! We now need to make an exception in case it is the first node:
                integral1_value(:, i) = &
                    integral1_value(:, i) - 0.5D0* ((Flux1(:, 1) - Umesh(i)*U(:, i)) + Flux2(:, 1) - Umesh(i+1)*U(:, i+1))
                integral1_value(:, i+1) = +0.5D0 * ((Flux1(:, 1) - Umesh(i)*U(:, i)) + Flux2(:, 1) - Umesh(i+1)*U(:, i+1))
        

            ELSE
                ! If we are not in a compression area, we will solve the integral using Guass quadrature: 
                ! In the Gauss quadrature, we use the Flux at some points inside the cell, not in the nodes, 
                ! this way the error commited in the linear flux approximation is less. 

                ! First we approximate the U at the given points using N0 = (1-phi)/2 and N1 = (1+phi)/2 (phi = +-sqrt(3))
               

                U1(:,1) = U(:,i)*n1 + U(:, i+1)*n0
                U2(:,1) = U(:,i+1)*n1 + U(:, i)*n0

                umesh1 = Umesh(i) * n1 + Umesh(i+1)*n0
                Umesh2 = Umesh(i+1)* n1 + Umesh(i)*n0

                ! We now obtain the flux in the given Us: 
                CALL getFlux(Flux1, U1(:,1))
                CALL getFlux(Flux2, U2(:,1))

                ! We solve the integral
                integral1_value(:, i) = integral1_value(:, i) - 0.5*(Flux2(:, 1) - Umesh2*U2(:, 1) + Flux1(:, 1) - Umesh1*U1(:, 1))
                    
                integral1_value(:, i+1) = & 
                    integral1_value(:, i+1) + 0.5*(Flux2(:, 1) - Umesh2*U2(:, 1) + Flux1(:, 1) - Umesh1*U1(:, 1))

            END IF

        END DO

    END SUBROUTINE solve_integral1

    !----------------------------- GET STATIC MATRIX A ----------------------------------------------------------------------

    SUBROUTINE get_static_A(vel_p, E_p, A)
        ! I know it may not be the most efficent way, but in order to keep a structured A matrix, it is calculated 
        ! on a node. 

        ! IN/OUT variables: 
        DOUBLE PRECISION, INTENT(IN) :: vel_p, E_p
        DOUBLE PRECISION, INTENT(INOUT) :: A(3,3)

        A(1, :) = [0.0D0, 1.0D0, 0.0D0]
        A(2, :) = [-0.5*(3-1.4D0)*vel_p*vel_p, (3.0D0-1.4D0)*vel_p, 1.4D0-1.0D0]
        A(3,:) = [(1.4D0 - 1.0D0)*vel_p**3 - 1.4D0*vel_p*E_p, 1.4D0*E_p - (3.0D0/2.0D0)*(1.4D0 - 1.0D0)*vel_p**2, 1.4D0*vel_p]
        
    END SUBROUTINE get_static_A

    ! ------------------------------ SOLVE INTEGRAL 2 ------------------------------------------------------------------------

    SUBROUTINE solve_integral2(U, Umesh, n_nodes, vel, E, integral2_value, Jacobian)
        ! IN/Out variables: 
        DOUBLE PRECISION, INTENT(IN) :: U(:,:), Umesh(:), vel(:), E(:), Jacobian(:)
        DOUBLE PRECISION, INTENT(INOUT) :: integral2_value(:, :)
        INTEGER, INTENT(IN) :: n_nodes

        ! Local variables: 
        DOUBLE PRECISION :: static_A1(3,3), static_A2(3,3), dynamic_A1(3,3), dynamic_A2(3,3), vel_int1, vel_int2, E_int1, &
        E_int2, der_U(3), n0, n1, Umesh_int1, Umesh_int2, i_matrix(3,3)
        INTEGER :: i

        i_matrix = reshape([1,0,0, 0,1,0, 0,0,1], [3,3])

        n0 = (1 - (1/SQRT(3.0D0)))/2
        n1 = (1 + (1/SQRT(3.0D0)))/2

        integral2_value = 0

        DO i = 1, n_nodes - 1

            ! First of all we interpolate velocity, energy and Umesh at the gauss points: 
            vel_int1 = vel(i)*n1 + vel(i+1)*n0
            vel_int2 = vel(i+1)*n1 + vel(i)*n0

            E_int1 = E(i)*n1 + E(i+1)*n0
            E_int2 = E(i+1)*n1 + E(i)*n0

            Umesh_int1 = Umesh(i)*n1 + Umesh(i+1)*n0
            Umesh_int2 = Umesh(i+1)*n1 + Umesh(i)*n0
            
            CALL get_static_A(vel_int1, E_int1, static_A1)
            CALL get_static_A(vel_int2, E_int2, static_A2)

            dynamic_A1 = static_A1 - Umesh_int1*i_matrix
            dynamic_A2 = static_A2 - Umesh_int2*i_matrix

            der_U = (U(:,i+1) - U(:,i))/2.0D0

            integral2_value(:, i)   = integral2_value(:, i)  &
             - 0.5D0 * (1/(Jacobian(i))) * MATMUL((MATMUL(dynamic_A2, dynamic_A2) + MATMUL(dynamic_A1, dynamic_A1)), der_U)

            integral2_value(:, i+1) = integral2_value(:, i+1) &
            + 0.5D0 * (1/(Jacobian(i))) * MATMUL((MATMUL(dynamic_A2, dynamic_A2) + MATMUL(dynamic_A1, dynamic_A1)), der_U)
        END DO  
        

    END SUBROUTINE solve_integral2

                



    


END MODULE solver_functions
            