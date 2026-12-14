!
! Copyright (C) 2026 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!----------------------------------------------------------------------------
MODULE aim_qe_h5_mod
  !--------------------------------------------------------------------------
  !! Fortran 2008 ISO_C_BINDING wrapper for canonical 14-group AIM HDF5
  !! (.h5 / .aimh5, libver V110) periodic plane-wave/PAW export.
  !
  USE ISO_C_BINDING
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: aim_qe_h5_export_c

  INTERFACE
    FUNCTION aim_qe_h5_export_c( &
        h5_path, wfx_path_opt, title, keywords, model, field_kind, &
        plot_num, n_atoms, atomic_numbers, nuclear_charges, coordinates_bohr, &
        lattice_bohr, reciprocal_inv_bohr, cell_volume_bohr3, net_charge, &
        n_electrons, energy_hartree, fermi_energy_hartree, ecutwfc_hartree, &
        ecutrho_hartree, n_spin, is_spinor, is_paw, n_kpoints, n_bands, &
        kpoints_cart_inv_bohr, kpoint_weights, occupations, energies_hartree, &
        n_species, species_symbols_flat, species_sym_stride, upf_paths_flat, &
        upf_path_stride, upf_names_flat, upf_name_stride, species_zv, &
        species_qcore, species_is_paw, nr1, nr2, nr3, nr1x, nr2x, nr3x, &
        integrated_electrons, density_grid ) RESULT( rc ) &
        BIND(C, NAME='aim_qe_h5_export_c')
      IMPORT :: C_CHAR, C_INT32_T, C_DOUBLE
      CHARACTER(KIND=C_CHAR), INTENT(IN) :: h5_path(*), wfx_path_opt(*)
      CHARACTER(KIND=C_CHAR), INTENT(IN) :: title(*), keywords(*), model(*), field_kind(*)
      INTEGER(C_INT32_T), VALUE :: plot_num, n_atoms
      REAL(C_DOUBLE), INTENT(IN) :: atomic_numbers(*), nuclear_charges(*), coordinates_bohr(*)
      REAL(C_DOUBLE), INTENT(IN) :: lattice_bohr(*), reciprocal_inv_bohr(*)
      REAL(C_DOUBLE), VALUE :: cell_volume_bohr3, net_charge, n_electrons
      REAL(C_DOUBLE), VALUE :: energy_hartree, fermi_energy_hartree
      REAL(C_DOUBLE), VALUE :: ecutwfc_hartree, ecutrho_hartree
      INTEGER(C_INT32_T), VALUE :: n_spin, is_spinor, is_paw, n_kpoints, n_bands
      REAL(C_DOUBLE), INTENT(IN) :: kpoints_cart_inv_bohr(*), kpoint_weights(*)
      REAL(C_DOUBLE), INTENT(IN) :: occupations(*), energies_hartree(*)
      INTEGER(C_INT32_T), VALUE :: n_species, species_sym_stride, upf_path_stride, upf_name_stride
      CHARACTER(KIND=C_CHAR), INTENT(IN) :: species_symbols_flat(*)
      CHARACTER(KIND=C_CHAR), INTENT(IN) :: upf_paths_flat(*), upf_names_flat(*)
      REAL(C_DOUBLE), INTENT(IN) :: species_zv(*), species_qcore(*)
      INTEGER(C_INT32_T), INTENT(IN) :: species_is_paw(*)
      INTEGER(C_INT32_T), VALUE :: nr1, nr2, nr3, nr1x, nr2x, nr3x
      REAL(C_DOUBLE), VALUE :: integrated_electrons
      REAL(C_DOUBLE), INTENT(IN) :: density_grid(*)
      INTEGER(C_INT32_T) :: rc
    END FUNCTION aim_qe_h5_export_c
  END INTERFACE

END MODULE aim_qe_h5_mod
