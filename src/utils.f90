MODULE utils
    IMPLICIT NONE

    ! This module contains the following small useful subroutines: 

        ! 1. GET_PRIMITIVES: Returns rho, u and p at each node, given U. 

        ! 2. LINSPACE: Emulates the python function linspace

        ! 3. shock_sens: Returns a list where each member is a node, indicates the presence of a shock
        ! using values ranging from 0 to 1. 

        ! 4. Get size: Returns the size of each element

CONTAINS
    !--------------- GET PRIMITIVE VARIABLES: ----------------------------------------------

    SUBROUTINE get_primitives(U, rho, vel, p)

        ! In / out variables: 
        DOUBLE PRECISION, INTENT(IN) :: U(: , :) 
        DOUBLE PRECISION, INTENT(OUT) :: rho(:), vel(:), p(:)

        ! Local variables: 
        DOUBLE PRECISION, ALLOCATABLE :: rho_u(:), rho_E(:), E(:)
        INTEGER :: n

        ! Before assigning values to variables, fortrand needs to know their size: 
        n = SIZE(U, 1)
        ALLOCATE(rho_U(n), rho_E(n), E(n))


        rho = U(1, :)
        rho_u = U(2, :)
        rho_E = U(3, :)

        vel = rho_u/rho
        E = rho_E / rho
        p = (E - 0.5D0 * vel * vel)* rho * (1.4D0 - 1D0)

        DEALLOCATE(rho_U, rho_E, E)

    END SUBROUTINE get_primitives

    !--------------- LINSPACE: ---------------------------------------------------------

    SUBROUTINE linspace(x_start, x_end, n_jumps, vec)
        ! In/Out variables
        DOUBLE PRECISION, INTENT(IN) :: x_start, x_end
        INTEGER, INTENT(IN) :: n_jumps
        DOUBLE PRECISION,  INTENT(OUT) :: vec(n_jumps + 1)

        ! Local variables
        INTEGER :: i
        DOUBLE PRECISION :: regular_cell_size

        ! This function is designed to generate the nodes position of the mesh given the 
        ! number of elements. If given x_start = 0, x_end = 1, #el = 2, it returns (0, 0.5, 1)
        
        regular_cell_size = (x_end - x_start)/(n_jumps)
        

        DO i = 1, n_jumps + 1
            vec(i) = x_start + regular_cell_size * (i - 1)
        END DO
    END SUBROUTINE linspace

    ! --------------- SHOCK DETECTOR ----------------------------------------------------

        SUBROUTINE shock_sensor(U, n_nodes, shock_sens)
            ! In/out variables: 
            DOUBLE PRECISION, INTENT(IN) :: U(:,:)
            INTEGER, INTENT(IN) :: n_nodes
            DOUBLE PRECISION, ALLOCATABLE, INTENT(OUT) :: shock_sens(:)

            ! Local variables: 
            INTEGER :: i
            DOUBLE PRECISION, ALLOCATABLE :: rho(:), vel(:), p(:)

            ALLOCATE(shock_sens(n_nodes), rho(n_nodes), vel(n_nodes), p(n_nodes))

            shock_sens = 0
            CALL get_primitives(U, rho, vel, p)

            ! The first and last node will be set to 0, no compression/dissipation is wanted there. 
            DO i = 2, n_nodes - 1
                shock_sens(i) = ABS(p(i-1) - 2.0d0*p(i) + p(i+1)) / ABS(p(i-1) + 2.0d0*p(i) + p(i+1))
            END DO

        END SUBROUTINE shock_sensor

    SUBROUTINE cell_sizes(mesh, n_nodes, sizes)
        ! In/out variables: 
        DOUBLE PRECISION, INTENT(IN) :: mesh(:)
        INTEGER, INTENT(IN) :: n_nodes
        DOUBLE PRECISION, ALLOCATABLE, INTENT(OUT) :: sizes(:)

        ! Local variables: 
        INTEGER :: i
        ALLOCATE(sizes(n_nodes - 1))

        sizes = 0.0D0
        DO i = 1, n_nodes - 1
            sizes(i) = mesh(i+1) - mesh(i)
            IF (sizes(i) < 0) THEN
                print *, "Negative cell size found between x = ", mesh(i), " and x = ", mesh(i+1)
            END IF
        END DO

    END SUBROUTINE cell_sizes

    SUBROUTINE save_snapshot_txt(time, ite, mesh, rho, vel, p, size_change, E_vect, force_loc, n_nodes)
        ! In/out variables
        INTEGER, INTENT(IN) :: ite, n_nodes
        DOUBLE PRECISION, INTENT(IN) :: time, mesh(:), rho(:), vel(:), p(:), size_change(:), E_vect(:), force_loc(:)

        ! Local variables: 
        CHARACTER(LEN = 45) :: filename
        INTEGER :: iunit, i ! I don't exactly understand how iunit is used


        ! We will generate the name of the file automatically, it will contain the 
        ! time value and the iteration number: 

        WRITE(filename, '(A, I4.4, A, F6.4, A)') "results/results_", ite, "_t_", time, ".txt" 

        ! With this name, we generate a new file: 
        OPEN(NEWUNIT=iunit, FILE=TRIM(filename), STATUS="UNKNOWN", ACTION="WRITE")

        ! Now we can add the headings: 
        WRITE(iunit,*) "X_pos   Size_change     rho     vel     p   stifness_E  force_L"

        ! We save the value on each node: 
        DO i = 1, n_nodes
            ! For the variables where we have the values on each element, we write the value of the 
            ! element on the right, and we will repeat the value of the last element. 
            IF (i < n_nodes) THEN
                WRITE(iunit, '(7F15.6)') mesh(i), size_change(i), rho(i), vel(i), p(i), E_vect(i), force_loc(i)
            ELSE
                WRITE(iunit, '(7F15.6)') mesh(i), size_change(i-1), rho(i), vel(i), p(i), E_vect(i-1), force_loc(i)
            END IF
        END DO

        CLOSE(iunit)

    END SUBROUTINE save_snapshot_txt

    !SUBROUTINE write_txt()






        






        
    
    
END MODULE utils
