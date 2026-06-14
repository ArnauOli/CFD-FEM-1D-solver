MODULE config

    ! This file is created in order to read the JSON configuration file. 
    USE json_module
    IMPLICIT NONE

    TYPE :: SimConfig
        ! Mesh
        DOUBLE PRECISION :: x_start
        DOUBLE PRECISION :: x_end
        INTEGER          :: n_elements

        ! Physics
        DOUBLE PRECISION :: gamma
        DOUBLE PRECISION :: x_disc
        DOUBLE PRECISION :: rho_L
        DOUBLE PRECISION :: rho_u_L
        DOUBLE PRECISION :: rho_E_L
        DOUBLE PRECISION :: rho_R
        DOUBLE PRECISION :: rho_u_R
        DOUBLE PRECISION :: rho_E_R
        DOUBLE PRECISION :: thr

        ! Elasticity: 
        DOUBLE PRECISION :: f_damp_fact
        DOUBLE PRECISION :: min_stifness
        DOUBLE PRECISION :: max_stifness

        ! Numerics
        DOUBLE PRECISION :: CFL
        DOUBLE PRECISION :: t_final
    END TYPE SimConfig

CONTAINS

    SUBROUTINE read_config( filename, cfg)
        CHARACTER(LEN=*), INTENT(IN)  :: filename
        TYPE(SimConfig),  INTENT(OUT) :: cfg
        TYPE(json_file) :: json
        LOGICAL         :: found

        CALL json%initialize()
        CALL json%load(filename=filename)

        IF (json%failed()) THEN
            PRINT *, "ERROR: No s'ha pogut llegir el fitxer: ", filename
            STOP
        END IF

        CALL json%get('mesh.x_start',    cfg%x_start,    found)
        CALL json%get('mesh.x_end',      cfg%x_end,      found)
        CALL json%get('mesh.n_elements', cfg%n_elements, found)

        CALL json%get('physics.gamma',                  cfg%gamma,         found)
        CALL json%get('physics.x_disc', cfg%x_disc, found)
        CALL json%get('physics.left_state.rho',         cfg%rho_L,         found)
        CALL json%get('physics.left_state.rho_vel',         cfg%rho_u_L,         found)
        CALL json%get('physics.left_state.rho_E',           cfg%rho_E_L,           found)
        CALL json%get('physics.right_state.rho',        cfg%rho_R,         found)
        CALL json%get('physics.right_state.rho_vel',        cfg%rho_u_R,         found)
        CALL json%get('physics.right_state.rho_E',          cfg%rho_E_R,           found)
        CALL json%get('physics.thr',          cfg%thr,           found)

        CALL json%get('Elastic_solver.f_damp_fact',          cfg%f_damp_fact,           found)
        CALL json%get('Elastic_solver.min_stifness',          cfg%min_stifness,           found)
        CALL json%get('Elastic_solver.max_stifness',          cfg%max_stifness,           found)

        CALL json%get('numerics.CFL',     cfg%CFL,     found)
        CALL json%get('numerics.t_final', cfg%t_final, found)

        CALL json%destroy()

    END SUBROUTINE read_config

END MODULE config