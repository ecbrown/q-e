!
! Copyright (C) 2026 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!----------------------------------------------------------------------------
MODULE aim_qe_bridge
  !--------------------------------------------------------------------------
  !! Optional Fortran 2008 ISO_C_BINDING bridge to amalgamated libaim 0.0.1
  !! (external/aim/{aim.h,aim.c}), gated on QE_ENABLE_AIM_DIRECT=OFF.
  !
  USE ISO_C_BINDING
  IMPLICIT NONE
  PRIVATE

  INTEGER(C_INT32_T), PARAMETER, PUBLIC :: AIM_OK              = 0_C_INT32_T
  INTEGER(C_INT32_T), PARAMETER, PUBLIC :: AIM_ERR_ARG         = -1_C_INT32_T
  INTEGER(C_INT32_T), PARAMETER, PUBLIC :: AIM_ERR_UNSUPPORTED = -8_C_INT32_T
  INTEGER(C_INT32_T), PARAMETER, PUBLIC :: AIM_EXEC_OSTHREAD   = 2_C_INT32_T
  INTEGER(C_INT32_T), PARAMETER, PUBLIC :: AIM_H5_IQA_AUTO     = 2_C_INT32_T

  PUBLIC :: aim_qe_direct_available
  PUBLIC :: aim_qe_direct_version
  PUBLIC :: aim_qe_select_kgrid
  PUBLIC :: aim_qe_run_h5_project

#if defined(__AIM_DIRECT)
  PUBLIC :: aim_version_major, aim_version_minor, aim_version_patch
  PUBLIC :: aim_ctx_create, aim_ctx_destroy
  PUBLIC :: aim_select_kgrid_auto
  PUBLIC :: aim_wfn_from_geometry, aim_wfn_destroy
  PUBLIC :: aim_crystal_model_from_geometry, aim_crystal_destroy
  PUBLIC :: aim_h5_run_project, aim_wfx_augment_from_h5

  INTERFACE
    FUNCTION aim_version_major() RESULT(v) BIND(C, NAME='aim_version_major')
      IMPORT :: C_INT32_T
      INTEGER(C_INT32_T) :: v
    END FUNCTION aim_version_major

    FUNCTION aim_version_minor() RESULT(v) BIND(C, NAME='aim_version_minor')
      IMPORT :: C_INT32_T
      INTEGER(C_INT32_T) :: v
    END FUNCTION aim_version_minor

    FUNCTION aim_version_patch() RESULT(v) BIND(C, NAME='aim_version_patch')
      IMPORT :: C_INT32_T
      INTEGER(C_INT32_T) :: v
    END FUNCTION aim_version_patch

    FUNCTION aim_ctx_create(backend, n_threads) RESULT(ctx) &
        BIND(C, NAME='aim_ctx_create')
      IMPORT :: C_INT32_T, C_PTR
      INTEGER(C_INT32_T), VALUE :: backend, n_threads
      TYPE(C_PTR) :: ctx
    END FUNCTION aim_ctx_create

    SUBROUTINE aim_ctx_destroy(ctx) BIND(C, NAME='aim_ctx_destroy')
      IMPORT :: C_PTR
      TYPE(C_PTR), VALUE :: ctx
    END SUBROUTINE aim_ctx_destroy

    FUNCTION aim_select_kgrid_auto(n_atoms, atom_xyz, lattice_vectors, &
        is_metallic, dim_periodic_out, nk_out3) RESULT(rc) &
        BIND(C, NAME='aim_select_kgrid_auto')
      IMPORT :: C_INT32_T, C_DOUBLE
      INTEGER(C_INT32_T), VALUE :: n_atoms, is_metallic
      REAL(C_DOUBLE), INTENT(IN) :: atom_xyz(*), lattice_vectors(*)
      INTEGER(C_INT32_T), INTENT(OUT) :: dim_periodic_out, nk_out3(*)
      INTEGER(C_INT32_T) :: rc
    END FUNCTION aim_select_kgrid_auto

    FUNCTION aim_wfn_from_geometry(ctx, n_atoms, nuclear_charges, atom_xyz, &
        net_charge, multiplicity, scf_energy_out) RESULT(wfn) &
        BIND(C, NAME='aim_wfn_from_geometry')
      IMPORT :: C_INT32_T, C_DOUBLE, C_PTR
      TYPE(C_PTR), VALUE :: ctx
      INTEGER(C_INT32_T), VALUE :: n_atoms, net_charge, multiplicity
      REAL(C_DOUBLE), INTENT(IN) :: nuclear_charges(*), atom_xyz(*)
      REAL(C_DOUBLE), INTENT(OUT) :: scf_energy_out
      TYPE(C_PTR) :: wfn
    END FUNCTION aim_wfn_from_geometry

    SUBROUTINE aim_wfn_destroy(wfn) BIND(C, NAME='aim_wfn_destroy')
      IMPORT :: C_PTR
      TYPE(C_PTR), VALUE :: wfn
    END SUBROUTINE aim_wfn_destroy

    FUNCTION aim_crystal_model_from_geometry(n_atoms, nuclear_charges, &
        atom_xyz, lattice_vectors) RESULT(cr) &
        BIND(C, NAME='aim_crystal_model_from_geometry')
      IMPORT :: C_INT32_T, C_DOUBLE, C_PTR
      INTEGER(C_INT32_T), VALUE :: n_atoms
      REAL(C_DOUBLE), INTENT(IN) :: nuclear_charges(*), atom_xyz(*), lattice_vectors(*)
      TYPE(C_PTR) :: cr
    END FUNCTION aim_crystal_model_from_geometry

    SUBROUTINE aim_crystal_destroy(cr) BIND(C, NAME='aim_crystal_destroy')
      IMPORT :: C_PTR
      TYPE(C_PTR), VALUE :: cr
    END SUBROUTINE aim_crystal_destroy

    FUNCTION aim_h5_run_project(ctx, h5_path, compute_iqa, populate_integrals, &
        n_cps_out, n_atoms_out) RESULT(rc) BIND(C, NAME='aim_h5_run_project')
      IMPORT :: C_INT32_T, C_CHAR, C_PTR
      TYPE(C_PTR), VALUE :: ctx
      CHARACTER(KIND=C_CHAR), INTENT(IN) :: h5_path(*)
      INTEGER(C_INT32_T), VALUE :: compute_iqa, populate_integrals
      INTEGER(C_INT32_T), INTENT(OUT) :: n_cps_out, n_atoms_out
      INTEGER(C_INT32_T) :: rc
    END FUNCTION aim_h5_run_project

    FUNCTION aim_wfx_augment_from_h5(in_wfx_path, h5_path, out_wfx_path) &
        RESULT(rc) BIND(C, NAME='aim_wfx_augment_from_h5')
      IMPORT :: C_INT32_T, C_CHAR
      CHARACTER(KIND=C_CHAR), INTENT(IN) :: in_wfx_path(*), h5_path(*), out_wfx_path(*)
      INTEGER(C_INT32_T) :: rc
    END FUNCTION aim_wfx_augment_from_h5
  END INTERFACE
#endif

CONTAINS

  !--------------------------------------------------------------------------
  LOGICAL FUNCTION aim_qe_direct_available()
    !------------------------------------------------------------------------
#if defined(__AIM_DIRECT)
    aim_qe_direct_available = .TRUE.
#else
    aim_qe_direct_available = .FALSE.
#endif
  END FUNCTION aim_qe_direct_available

  !--------------------------------------------------------------------------
  SUBROUTINE aim_qe_direct_version( major, minor, patch )
    !------------------------------------------------------------------------
    INTEGER, INTENT(OUT) :: major, minor, patch
#if defined(__AIM_DIRECT)
    major = INT( aim_version_major() )
    minor = INT( aim_version_minor() )
    patch = INT( aim_version_patch() )
#else
    major = 0
    minor = 0
    patch = 0
#endif
  END SUBROUTINE aim_qe_direct_version

  !--------------------------------------------------------------------------
  INTEGER FUNCTION aim_qe_select_kgrid( nat, tau_bohr, at_bohr, is_metallic, &
      dim_periodic, nk )
    !------------------------------------------------------------------------
    INTEGER, INTENT(IN) :: nat
    REAL(C_DOUBLE), INTENT(IN) :: tau_bohr(3,nat), at_bohr(3,3)
    LOGICAL, INTENT(IN) :: is_metallic
    INTEGER, INTENT(OUT) :: dim_periodic, nk(3)
#if defined(__AIM_DIRECT)
    INTEGER(C_INT32_T) :: dim_c, nk_c(3), met_c
    met_c = MERGE( 1_C_INT32_T, 0_C_INT32_T, is_metallic )
    aim_qe_select_kgrid = INT( aim_select_kgrid_auto( &
      INT(nat, C_INT32_T), tau_bohr, at_bohr, met_c, dim_c, nk_c ) )
    dim_periodic = INT( dim_c )
    nk = INT( nk_c )
#else
    dim_periodic = 3
    nk = 0
    aim_qe_select_kgrid = INT( AIM_ERR_UNSUPPORTED )
#endif
  END FUNCTION aim_qe_select_kgrid

  !--------------------------------------------------------------------------
  INTEGER FUNCTION aim_qe_run_h5_project( h5_path, n_threads, n_cps, n_atoms )
    !------------------------------------------------------------------------
    CHARACTER(LEN=*), INTENT(IN) :: h5_path
    INTEGER, INTENT(IN) :: n_threads
    INTEGER, INTENT(OUT) :: n_cps, n_atoms
#if defined(__AIM_DIRECT)
    TYPE(C_PTR) :: ctx
    INTEGER(C_INT32_T) :: nc_c, na_c, rc_c
    ctx = aim_ctx_create( AIM_EXEC_OSTHREAD, INT(n_threads, C_INT32_T) )
    IF ( .NOT. C_ASSOCIATED( ctx ) ) THEN
      n_cps = 0
      n_atoms = 0
      aim_qe_run_h5_project = INT( AIM_ERR_ARG )
      RETURN
    END IF
    rc_c = aim_h5_run_project( ctx, TRIM(h5_path) // C_NULL_CHAR, &
      AIM_H5_IQA_AUTO, 1_C_INT32_T, nc_c, na_c )
    CALL aim_ctx_destroy( ctx )
    n_cps = INT( nc_c )
    n_atoms = INT( na_c )
    aim_qe_run_h5_project = INT( rc_c )
#else
    n_cps = 0
    n_atoms = 0
    aim_qe_run_h5_project = INT( AIM_ERR_UNSUPPORTED )
#endif
  END FUNCTION aim_qe_run_h5_project

END MODULE aim_qe_bridge
