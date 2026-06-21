MODULE elastic_solver
    
    USE utils
    IMPLICIT NONE

    

    ! This module contains all subroutines related to the elasticity solver. Here is where the mesh is moved:
    
    ! 1. Force vector: This functions returns a vector with the location of the force attractor.

    ! 2. Adequate F_damp and E: This functions helps us find an adequate value for the % of nodes to compress
    !    and the stifness of the matrix given the size of the mesh. 

    ! 3. Set E_vector: This functions assigns a value of E to each node. 

    ! 4. Get displacements: This function computes the displacements for each node. 

    ! 5. Apply displacements: This functions returns the updated postion of each
    !    element, and the change in length of the element (%).

    ! 6. Mesh velocity: This funcion calculates the velocity of each node, given the displacements and the dt.
    ! (This works considering that the adaptation takes place in a single timestep)

    

CONTAINS
    
    !------------------- FORCE VECTOR ---------------------------------------------------------------------
    SUBROUTINE  force_vector(U, n_nodes, thr, force_loc, fdamp_fact, shock_sens, f_damp_fact1)

        ! Declaration IN/OUT variables:
        DOUBLE PRECISION, INTENT(IN) :: U(:, :), thr
        INTEGER, INTENT(IN) :: n_nodes
        DOUBLE PRECISION, INTENT(IN) :: f_damp_fact1
        DOUBLE PRECISION, INTENT(INOUT) :: force_loc(:)
        DOUBLE PRECISION, INTENT(INOUT) :: fdamp_fact
        DOUBLE PRECISION, INTENT(INOUT) :: shock_sens(:)

        ! Local variables: 
        DOUBLE PRECISION :: shock_L, shock_R
        INTEGER ::nodes_damp, i, j, k, m, n
        
        force_loc = 0
        CALL shock_sensor(U, n_nodes, shock_sens)


        CALL get_adecuate_F(n_nodes, f_damp_fact1, fdamp_fact)

        nodes_damp = INT(n_nodes * fdamp_fact) + 1

        DO i = 1, n_nodes
            if (shock_sens(i) > thr) then
                if (i > 1) then
                    shock_L = shock_sens(i-1)
                else 
                    shock_L = 0.0D0
                end if

                if (i < n_nodes) then
                    
                    shock_R = shock_sens(i+1)
                else
                    shock_R = 0.0D0
                end if


                if (shock_L - shock_R > 0) then
                    force_loc(i -1) = 1
                    force_loc(i) = -1
                else
                    force_loc(i) = 1
                    force_loc(i+1) = -1
                end if
            end if

            ! Now we create the Force Ramp: 

            ! The strategy is to detect if a node has F = 1, and then do the ramp: 
        DO j = 1, n_nodes
            IF (force_loc(j) == 1) then
                DO k = 1, nodes_damp
                    IF ((j-k) > 0 .AND. (j-k) < n_nodes) then
                        force_loc(j-k) = MAX((1 - ((1.0D0/DBLE(nodes_damp))*k)), force_loc(j-k))
                    END IF
                END DO
            END IF
        END DO

        ! Now the same but with nodes = 1: 
        DO m = 1, n_nodes
            IF (force_loc(m) == -1) then
                DO n = 1, nodes_damp
                    IF ((m +n) > 0 .AND. (m+n) < n_nodes) then
                        force_loc(m+n) = MIN((-1 + ((1.0D0/DBLE(nodes_damp))*n)), force_loc(m+n))
                    END IF
                END DO
            END IF
        END DO



        end DO

    END SUBROUTINE force_vector


    !------------------- ADEQUATE FORCE DAMP-------------------------------------------------

    SUBROUTINE get_adecuate_F(n_nodes, F_damp1, F_damp)
        !In/out variables
        DOUBLE PRECISION, INTENT(IN) :: F_damp1
        DOUBLE PRECISION, INTENT(INOUT) :: F_damp
        INTEGER, INTENT (IN) :: n_nodes
        
        F_damp = F_damp1*(0.5D0)**(LOG10(DBLE(n_nodes)/10.0D0))

    END SUBROUTINE get_adecuate_F


    !------------------- ADEQUATE E -------------------------------------------------------

    SUBROUTINE get_adecuate_E(n_nodes, E_max, E_max1)
        !In/out variables
        DOUBLE PRECISION, INTENT(INOUT) :: E_max
        DOUBLE PRECISION, INTENT(IN) :: E_max1
        INTEGER, INTENT (IN) :: n_nodes
        
        E_max = E_max1*(7.5D0)**(LOG10(DBLE(n_nodes)/10.0D0))
        PRINT *, "E_max: ", E_max
    END SUBROUTINE get_adecuate_E

    !------------------- E setter ---------------------------------------------------------------------

    SUBROUTINE set_E(n_nodes, force_loc, fdamp_fact, E_min, E_max, E_vector, E_max1)
        ! F damp is corrected when it reaches this subroutine, E_max isn't. 
        DOUBLE PRECISION, INTENT(IN) :: force_loc(:), E_min, fdamp_fact
        DOUBLE PRECISION, INTENT(INOUT) :: E_max
        DOUBLE PRECISION, INTENT(IN) :: E_max1
        INTEGER, INTENT(IN) :: n_nodes
        DOUBLE PRECISION, INTENT(INOUT) :: E_vector(:)

        ! Local variables: 
        INTEGER :: n_damp_ele, i, j, k
        DOUBLE PRECISION :: slope
        
        ! We start by correcting the E_max: 
        CALL get_adecuate_E(n_nodes, E_max, E_max1)


        ! We calculate the number of elements that will be damped 
        ! (Additional 30% of damping in the E compared to the force)
        n_damp_ele = INT((n_nodes - 1) * fdamp_fact*1.3D0) + 1

        ! And we add the slope of the ramp: 
        slope = (E_max - E_min)/DBLE(n_damp_ele)
    

        DO i=1, n_nodes - 1
            E_vector(i) = E_min
        END DO

        ! We generate the ramps: 
        DO j = 1, n_nodes
            IF (force_loc(j) == 1.0D0) THEN
                DO k = 1, n_damp_ele
                    IF ((j - k + 1) > 0 .AND. (j - k + 1) < n_nodes - 1 ) THEN
                        E_vector(j-k + 1) = MAX(E_min + slope*(n_damp_ele - k + 1), E_vector(j-k + 1))
                    END IF
                    IF ((j + k - 1) > 0 .AND. (j + k - 1) < n_nodes - 1) THEN
                        E_vector(j + k - 1) = MAX(E_min + slope * (n_damp_ele - k + 1), E_vector(j + k -1))
                    END IF
                END DO
            END IF
        END DO

    END SUBROUTINE set_E




    !------------------- DISPLACEMENT SOLVER ---------------------------------------------------------------------


    SUBROUTINE find_displacement(force_loc, n_nodes, E_vect, disp)
        ! In and out variables: 
        DOUBLE PRECISION, INTENT(IN) :: force_loc(:), E_vect(:)
        INTEGER, INTENT(IN) :: n_nodes
        DOUBLE PRECISION, INTENT(INOUT) :: disp(:)

        ! Local variables: 
        INTEGER :: i, info
        DOUBLE PRECISION, ALLOCATABLE :: sup_D(:), main_D(:), inf_D(:), helper(:)
        
        
        !Now we generate the mass matrix: 
        ALLOCATE(sup_D(n_nodes - 1), main_D(n_nodes), inf_D(n_nodes - 1), helper(n_nodes))
        
        ! In order to solve the system, we need the diagonal and both the superior and 
        ! inferior diagonals of the mass matrix: 
        sup_D = 0.0D0
        main_D = 0.0D0
        inf_D = 0.0D0

        helper = force_loc
        DO i = 1, n_nodes-1
            main_D(i) = main_D(i) + E_vect(i)
            main_D(i +1) = main_D(i +1) + E_vect(i)
            sup_D(i) = - E_vect(i)
            inf_D(i) = -E_vect(i)
        END DO

        ! In order to make the displacements of the first and last node equal to 0,
        ! the first and last elements of the main mass matrix diagonal need to be 1, 
        ! and the subdiagonals 0: 
        
        main_D(1) = 1.0D0
        sup_D(1) = 0.0D0
        helper(1) = 0.0D0
        main_D(n_nodes) = 1.0D0
        helper(n_nodes) = 0.0D0
        inf_D(n_nodes - 1) = 0.0D0

        CALL dgtsv(n_nodes, 1, inf_D, main_D, sup_D, helper, n_nodes, info)

        ! Error analysis
        IF (info == 0) THEN
            disp = helper ! We get the displacements results
        ELSE
            PRINT *, "There has been a problem solving the elasticity. Info =", info
            disp = 0.0D0
        END IF
        DEALLOCATE(sup_D, main_D, inf_D, helper)
    END SUBROUTINE find_displacement

    !------------------- APPLY DISPLACEMENTS ---------------------------------------------------------------------

    SUBROUTINE apply_displacements(mesh, mesh_i, n_nodes, displacements, size_change, new_sizes, old_sizes)
        !In/Out variables: 
        DOUBLE PRECISION, INTENT(IN) :: displacements(:), mesh_i(:)
        DOUBLE PRECISION, INTENT(INOUT) :: mesh(:)
        DOUBLE PRECISION, INTENT(INOUT) :: size_change(:), new_sizes(:), old_sizes(:)
        INTEGER, INTENT(IN) :: n_nodes
        

        mesh = mesh + displacements

        CALL cell_sizes(mesh_i, n_nodes, old_sizes)

        CALL cell_sizes(mesh, n_nodes, new_sizes)

        size_change = (old_sizes - new_sizes) / old_sizes

    END SUBROUTINE

    !------------------- GET MESH VELOCITY ---------------------------------------------------------------------
    SUBROUTINE get_m_velocity(displacements, dt, n_nodes, Umesh)
        !In/out variables: 
        DOUBLE PRECISION, INTENT(IN):: dt, displacements(:)
        DOUBLE PRECISION, INTENT(INOUT) :: Umesh(:)
        INTEGER, INTENT(IN) :: n_nodes

        Umesh = displacements / dt 

    END SUBROUTINE
        


            
        
                
                


        





















END MODULE elastic_solver