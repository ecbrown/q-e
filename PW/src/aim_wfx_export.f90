!
! Copyright (C) 2026 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!----------------------------------------------------------------------------
MODULE aim_wfx_export
  !--------------------------------------------------------------------------
  !! Standalone AIM-WFX-3.0 plane-wave and PAW all-electron field/metadata
  !! exporter for Quantum ESPRESSO, gated on QE_AIM_EXPORT_DIR.
  !
  USE kinds, ONLY : DP
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: aim_export_pw_wfx, aim_export_field_wfx, aim_get_export_dir
  PUBLIC :: aim_element_z

CONTAINS

  !--------------------------------------------------------------------------
  FUNCTION aim_get_export_dir( export_dir ) RESULT( active )
    !------------------------------------------------------------------------
    USE io_global, ONLY : ionode, ionode_id
    USE mp,        ONLY : mp_bcast
    USE mp_world,  ONLY : world_comm
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(OUT) :: export_dir
    LOGICAL :: active
    INTEGER :: length

    export_dir = ' '
    length = 0
    IF ( ionode ) THEN
      CALL get_environment_variable( 'QE_AIM_EXPORT_DIR', export_dir, length=length )
      IF ( length <= 0 ) export_dir = ' '
    END IF
    CALL mp_bcast( export_dir, ionode_id, world_comm )
    active = ( LEN_TRIM( export_dir ) > 0 )
  END FUNCTION aim_get_export_dir

  !--------------------------------------------------------------------------
  PURE INTEGER FUNCTION aim_element_z( sym )
    !------------------------------------------------------------------------
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: sym
    CHARACTER(LEN=2) :: s
    CHARACTER(LEN=2), PARAMETER :: ptab(118) = (/ &
      'H ', 'He', 'Li', 'Be', 'B ', 'C ', 'N ', 'O ', 'F ', 'Ne', &
      'Na', 'Mg', 'Al', 'Si', 'P ', 'S ', 'Cl', 'Ar', 'K ', 'Ca', &
      'Sc', 'Ti', 'V ', 'Cr', 'Mn', 'Fe', 'Co', 'Ni', 'Cu', 'Zn', &
      'Ga', 'Ge', 'As', 'Se', 'Br', 'Kr', 'Rb', 'Sr', 'Y ', 'Zr', &
      'Nb', 'Mo', 'Tc', 'Ru', 'Rh', 'Pd', 'Ag', 'Cd', 'In', 'Sn', &
      'Sb', 'Te', 'I ', 'Xe', 'Cs', 'Ba', 'La', 'Ce', 'Pr', 'Nd', &
      'Pm', 'Sm', 'Eu', 'Gd', 'Tb', 'Dy', 'Ho', 'Er', 'Tm', 'Yb', &
      'Lu', 'Hf', 'Ta', 'W ', 'Re', 'Os', 'Ir', 'Pt', 'Au', 'Hg', &
      'Tl', 'Pb', 'Bi', 'Po', 'At', 'Rn', 'Fr', 'Ra', 'Ac', 'Th', &
      'Pa', 'U ', 'Np', 'Pu', 'Am', 'Cm', 'Bk', 'Cf', 'Es', 'Fm', &
      'Md', 'No', 'Lr', 'Rf', 'Db', 'Sg', 'Bh', 'Hs', 'Mt', 'Ds', &
      'Rg', 'Cn', 'Nh', 'Fl', 'Mc', 'Lv', 'Ts', 'Og' /)
    INTEGER :: i, k, c1, c2

    s = ADJUSTL( sym )
    c1 = IACHAR( s(1:1) )
    IF ( c1 >= IACHAR('a') .AND. c1 <= IACHAR('z') ) s(1:1) = ACHAR( c1 - 32 )
    IF ( LEN_TRIM( s ) >= 2 ) THEN
      c2 = IACHAR( s(2:2) )
      IF ( c2 >= IACHAR('A') .AND. c2 <= IACHAR('Z') ) s(2:2) = ACHAR( c2 + 32 )
      IF ( s(2:2) < 'a' .OR. s(2:2) > 'z' ) s(2:2) = ' '
    END IF
    aim_element_z = 0
    DO i = 1, 118
      k = i
      IF ( s == ptab(k) ) THEN
        aim_element_z = k
        RETURN
      END IF
    END DO
  END FUNCTION aim_element_z

  !--------------------------------------------------------------------------
  SUBROUTINE aim_export_pw_wfx( rho_r_local )
    !------------------------------------------------------------------------
    USE fft_base,    ONLY : dfftp
    USE scatter_mod, ONLY : gather_grid
    USE io_global,   ONLY : ionode
    IMPLICIT NONE
    REAL(DP), INTENT(IN) :: rho_r_local(:)
    CHARACTER(LEN=512) :: export_dir
    REAL(DP), ALLOCATABLE :: rho_full(:)

    IF ( .NOT. aim_get_export_dir( export_dir ) ) RETURN
    ALLOCATE( rho_full( dfftp%nr1x * dfftp%nr2x * dfftp%nr3x ) )
    rho_full = 0.0_DP
    CALL gather_grid( dfftp, rho_r_local, rho_full )
    IF ( ionode ) THEN
      CALL aim_export_field_wfx( 0, rho_full, dfftp%nr1x, dfftp%nr2x, dfftp%nr3x, &
                                 dfftp%nr1, dfftp%nr2, dfftp%nr3, 'pw_pseudo' )
    END IF
    DEALLOCATE( rho_full )
  END SUBROUTINE aim_export_pw_wfx

  !--------------------------------------------------------------------------
  SUBROUTINE aim_export_field_wfx( plot_num, field_full, nr1x, nr2x, nr3x, &
                                   nr1, nr2, nr3, tag_opt )
    !------------------------------------------------------------------------
    USE constants,        ONLY : tpi
    USE cell_base,        ONLY : at, bg, alat, omega, ibrav, tpiba
    USE ions_base,        ONLY : nat, nsp, ityp, tau, zv, atm
    USE klist,            ONLY : nkstot, xk, wk, nelec, tot_charge
    USE wvfct,            ONLY : nbnd, wg, et
    USE lsda_mod,         ONLY : nspin
    USE noncollin_module, ONLY : noncolin, lspinorb
    USE gvecw,            ONLY : ecutwfc
    USE gvect,            ONLY : ngm_g
    USE gvecs,            ONLY : dual
    USE ener,             ONLY : etot, ef
    USE funct,            ONLY : get_dft_short
    USE paw_variables,    ONLY : okpaw
    USE uspp,             ONLY : okvan
    USE uspp_param,       ONLY : upf
    USE atom,             ONLY : rgrid
    USE io_files,         ONLY : prefix, pseudo_dir, psfile, create_directory
    USE io_global,        ONLY : ionode
    USE run_info,         ONLY : title
#if defined(__AIM_H5)
    USE ISO_C_BINDING,    ONLY : C_CHAR, C_INT32_T, C_DOUBLE, C_NULL_CHAR
    USE aim_qe_h5_mod,    ONLY : aim_qe_h5_export_c
#endif
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: plot_num, nr1x, nr2x, nr3x, nr1, nr2, nr3
    REAL(DP), INTENT(IN) :: field_full( nr1x, nr2x, nr3x )
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: tag_opt

    CHARACTER(LEN=512) :: export_dir, out_wfx, clean_title
    CHARACTER(LEN=64)  :: field_kind, tag_str, dft_short
    CHARACTER(LEN=128) :: model_str
    INTEGER :: ounit, ios, ia, ik, ib, nt, i, j, k, z_at, msh_nt, n_edf_shells
    INTEGER :: length
    REAL(DP) :: q_int, dv, q_core_shell, q_core_tot, r_rms, z_val_tot, z_atom_tot
    REAL(DP) :: lat_bohr(3,3), rec_bohr(3,3)
    INTEGER, ALLOCATABLE :: atom_z(:)
    REAL(DP), ALLOCATABLE :: atom_xyz(:,:), q_nuc(:)
#if defined(__AIM_H5)
    CHARACTER(LEN=512) :: out_h5, out_aimh5, sp_path
    CHARACTER(LEN=64)  :: kw_str
    CHARACTER(KIND=C_CHAR), ALLOCATABLE :: sp_syms(:), sp_paths(:), sp_names(:)
    REAL(C_DOUBLE), ALLOCATABLE :: xk_cart(:,:), et_ha(:,:), sp_zv(:), sp_qcore(:)
    INTEGER(C_INT32_T), ALLOCATABLE :: sp_ipaw(:)
    REAL(C_DOUBLE) :: nelec_h5
    INTEGER(C_INT32_T) :: h5_rc, is_spinor_i, is_paw_i
    INTEGER :: s_idx
#endif

    IF ( .NOT. ionode ) RETURN
    export_dir = ' '
    length = 0
    CALL get_environment_variable( 'QE_AIM_EXPORT_DIR', export_dir, length=length )
    IF ( length <= 0 .OR. LEN_TRIM( export_dir ) == 0 ) RETURN

    CALL create_directory( TRIM( export_dir ) )

    IF ( plot_num == 0 ) THEN
      field_kind = 'pseudo'
    ELSE IF ( plot_num == 17 ) THEN
      field_kind = 'paw_ae_valence'
    ELSE IF ( plot_num == 21 ) THEN
      field_kind = 'paw_ae_total'
    ELSE
      WRITE( field_kind, '(A,I0)' ) 'plot_', plot_num
    END IF

    IF ( PRESENT( tag_opt ) ) THEN
      tag_str = TRIM( tag_opt )
    ELSE
      tag_str = TRIM( field_kind )
    END IF

    IF ( export_dir(LEN_TRIM(export_dir):LEN_TRIM(export_dir)) == '/' ) THEN
      WRITE( out_wfx, '(A,A,"_",A,".aim.wfx")' ) TRIM( export_dir ), TRIM( prefix ), TRIM( tag_str )
    ELSE
      WRITE( out_wfx, '(A,"/",A,"_",A,".aim.wfx")' ) TRIM( export_dir ), TRIM( prefix ), TRIM( tag_str )
    END IF

    lat_bohr(:,:) = at(:,:) * alat
    rec_bohr(:,:) = bg(:,:) * tpiba

    ALLOCATE( atom_z(nat), atom_xyz(3,nat), q_nuc(nat) )
    z_val_tot = 0.0_DP
    z_atom_tot = 0.0_DP
    DO ia = 1, nat
      nt = ityp(ia)
      z_at = aim_element_z( atm(nt) )
      IF ( z_at <= 0 ) z_at = NINT( upf(nt)%zmesh )
      IF ( z_at <= 0 ) z_at = NINT( zv(nt) )
      atom_z(ia) = z_at
      atom_xyz(:,ia) = tau(:,ia) * alat
      IF ( plot_num == 21 ) THEN
        q_nuc(ia) = DBLE( z_at )
      ELSE
        q_nuc(ia) = zv(nt)
      END IF
      z_val_tot = z_val_tot + zv(nt)
      z_atom_tot = z_atom_tot + DBLE( z_at )
    END DO

    dv = omega / DBLE( MAX( 1, nr1 ) * MAX( 1, nr2 ) * MAX( 1, nr3 ) )
    q_int = 0.0_DP
    DO k = 1, nr3
      DO j = 1, nr2
        DO i = 1, nr1
          q_int = q_int + field_full(i, j, k)
        END DO
      END DO
    END DO
    q_int = q_int * dv

    dft_short = TRIM( ADJUSTL( get_dft_short() ) )
    IF ( LEN_TRIM( dft_short ) == 0 ) dft_short = 'KS-DFT'
    IF ( okpaw ) THEN
      WRITE( model_str, '(A," Plane-Wave PAW (nspin=",I0,", noncolin=",L1,", lspinorb=",L1,")")' ) &
        TRIM( dft_short ), nspin, noncolin, lspinorb
    ELSE IF ( okvan ) THEN
      WRITE( model_str, '(A," Plane-Wave USPP (nspin=",I0,", noncolin=",L1,")")' ) &
        TRIM( dft_short ), nspin, noncolin
    ELSE
      WRITE( model_str, '(A," Plane-Wave NCPP (nspin=",I0,", noncolin=",L1,")")' ) &
        TRIM( dft_short ), nspin, noncolin
    END IF

    clean_title = TRIM( ADJUSTL( title ) )
    IF ( LEN_TRIM( clean_title ) == 0 ) clean_title = TRIM( prefix )

    OPEN( NEWUNIT=ounit, FILE=TRIM( out_wfx ), STATUS='REPLACE', ACTION='WRITE', IOSTAT=ios )
    IF ( ios /= 0 ) THEN
      DEALLOCATE( atom_z, atom_xyz, q_nuc )
      RETURN
    END IF

    WRITE( ounit, '(A)' ) '<Title>'
    WRITE( ounit, '(1X,A)' ) TRIM( clean_title )
    WRITE( ounit, '(A)' ) '</Title>'
    WRITE( ounit, '(A)' ) '<Keywords>'
    IF ( okpaw ) THEN
      WRITE( ounit, '(A)' ) ' PLANE_WAVE PAW PERIODIC'
    ELSE
      WRITE( ounit, '(A)' ) ' PLANE_WAVE PERIODIC'
    END IF
    WRITE( ounit, '(A)' ) '</Keywords>'
    WRITE( ounit, '(A,/,1X,I0,/,A)' ) '<Number of Nuclei>', nat, '</Number of Nuclei>'
    WRITE( ounit, '(A,/,1X,ES24.16E3,/,A)' ) '<Net Charge>', tot_charge, '</Net Charge>'
    IF ( plot_num == 21 ) THEN
      WRITE( ounit, '(A,/,1X,ES24.16E3,/,A)' ) '<Number of Electrons>', &
        nelec + (z_atom_tot - z_val_tot), '</Number of Electrons>'
    ELSE
      WRITE( ounit, '(A,/,1X,ES24.16E3,/,A)' ) '<Number of Electrons>', nelec, '</Number of Electrons>'
    END IF
    WRITE( ounit, '(A,/,1X,A,/,A)' ) '<Model>', TRIM( model_str ), '</Model>'

    WRITE( ounit, '(A)' ) '<Atomic Numbers>'
    DO ia = 1, nat
      WRITE( ounit, '(1X,I0)' ) atom_z(ia)
    END DO
    WRITE( ounit, '(A)' ) '</Atomic Numbers>'

    WRITE( ounit, '(A)' ) '<Nuclear Charges>'
    DO ia = 1, nat
      WRITE( ounit, '(1X,ES24.16E3)' ) q_nuc(ia)
    END DO
    WRITE( ounit, '(A)' ) '</Nuclear Charges>'

    WRITE( ounit, '(A)' ) '<Nuclear Cartesian Coordinates>'
    DO ia = 1, nat
      WRITE( ounit, '(3(1X,ES24.16E3))' ) atom_xyz(1,ia), atom_xyz(2,ia), atom_xyz(3,ia)
    END DO
    WRITE( ounit, '(A)' ) '</Nuclear Cartesian Coordinates>'

    WRITE( ounit, '(A,/,1X,ES24.16E3,/,A)' ) &
      '<Energy = T + Vne + Vee + Vnn>', etot * 0.5_DP, '</Energy = T + Vne + Vee + Vnn>'

    WRITE( ounit, '(A)' ) '<AIM Extended WFX Version>'
    WRITE( ounit, '(A)' ) ' AIM-WFX-3.0  Quantum-ESPRESSO'
    WRITE( ounit, '(A)' ) '</AIM Extended WFX Version>'

    WRITE( ounit, '(A)' ) '<Periodic Lattice and Reciprocal Grid>'
    WRITE( ounit, '(A,I0)' ) ' periodicity_dim ', 3
    WRITE( ounit, '(A,I0)' ) ' ibrav ', ibrav
    WRITE( ounit, '(A,ES24.16E3)' ) ' cell_volume_bohr3 ', omega
    WRITE( ounit, '(A,ES24.16E3,1X,ES24.16E3,1X,I0)' ) ' pw_cutoffs_hartree_ngm ', &
      ecutwfc * 0.5_DP, ecutwfc * dual * 0.5_DP, ngm_g
    WRITE( ounit, '(A,ES24.16E3)' ) ' fermi_energy_hartree ', ef * 0.5_DP
    WRITE( ounit, '(A)' ) ' <Unit Cell Lattice Vectors Bohr>'
    DO j = 1, 3
      WRITE( ounit, '(3(1X,ES24.16E3))' ) lat_bohr(1,j), lat_bohr(2,j), lat_bohr(3,j)
    END DO
    WRITE( ounit, '(A)' ) ' </Unit Cell Lattice Vectors Bohr>'
    WRITE( ounit, '(A)' ) ' <Reciprocal Lattice Vectors InvBohr>'
    DO j = 1, 3
      WRITE( ounit, '(3(1X,ES24.16E3))' ) rec_bohr(1,j), rec_bohr(2,j), rec_bohr(3,j)
    END DO
    WRITE( ounit, '(A)' ) ' </Reciprocal Lattice Vectors InvBohr>'
    WRITE( ounit, '(A)' ) ' <K Points and Weights>'
    WRITE( ounit, '(1X,I0,1X,I0)' ) nkstot, nbnd
    DO ik = 1, nkstot
      WRITE( ounit, '(I6,4(1X,ES24.16E3))' ) ik, xk(1,ik)*tpiba, xk(2,ik)*tpiba, &
        xk(3,ik)*tpiba, wk(ik)
    END DO
    WRITE( ounit, '(A)' ) ' </K Points and Weights>'
    WRITE( ounit, '(A)' ) ' <Band Occupations and Energies Hartree>'
    DO ik = 1, nkstot
      DO ib = 1, nbnd
        WRITE( ounit, '(2(1X,I0),2(1X,ES24.16E3))' ) ik, ib, wg(ib,ik), et(ib,ik)*0.5_DP
      END DO
    END DO
    WRITE( ounit, '(A)' ) ' </Band Occupations and Energies Hartree>'
    WRITE( ounit, '(A)' ) '</Periodic Lattice and Reciprocal Grid>'

    ! UPF / PAW core <EDF> restoration metadata
    n_edf_shells = 0
    DO nt = 1, nsp
      z_at = aim_element_z( atm(nt) )
      IF ( z_at <= 0 ) z_at = NINT( upf(nt)%zmesh )
      IF ( upf(nt)%tpawp .OR. upf(nt)%nlcc .OR. (DBLE(z_at) - zv(nt) > 1.0E-6_DP) ) THEN
        n_edf_shells = n_edf_shells + 1
      END IF
    END DO
    WRITE( ounit, '(A)' ) '<Pseudopotential and Core Reconstruction>'
    WRITE( ounit, '(1X,A)' ) MERGE( 'PAW_AUGMENTATION', 'PSEUDOPOTENTIAL ', okpaw )
    WRITE( ounit, '(1X,I0,1X,I0)' ) nsp, n_edf_shells
    DO nt = 1, nsp
      z_at = aim_element_z( atm(nt) )
      IF ( z_at <= 0 ) z_at = NINT( upf(nt)%zmesh )
      q_core_tot = MAX( 0.0_DP, DBLE( z_at ) - zv(nt) )
      q_core_shell = 0.0_DP
      r_rms = 0.0_DP
      IF ( upf(nt)%tpawp .AND. ALLOCATED( upf(nt)%paw%ae_rho_atc ) ) THEN
        msh_nt = MIN( SIZE( upf(nt)%paw%ae_rho_atc ), SIZE( rgrid(nt)%r ) )
        DO i = 1, msh_nt
          q_core_shell = q_core_shell + upf(nt)%paw%ae_rho_atc(i) * &
            (rgrid(nt)%r(i)**2) * rgrid(nt)%rab(i)
          r_rms = r_rms + upf(nt)%paw%ae_rho_atc(i) * &
            (rgrid(nt)%r(i)**4) * rgrid(nt)%rab(i)
        END DO
        q_core_shell = q_core_shell * 2.0_DP * tpi
        r_rms = r_rms * 2.0_DP * tpi
      ELSE IF ( upf(nt)%nlcc .AND. ALLOCATED( upf(nt)%rho_atc ) ) THEN
        msh_nt = MIN( SIZE( upf(nt)%rho_atc ), SIZE( rgrid(nt)%r ) )
        DO i = 1, msh_nt
          q_core_shell = q_core_shell + upf(nt)%rho_atc(i) * &
            (rgrid(nt)%r(i)**2) * rgrid(nt)%rab(i)
        END DO
        q_core_shell = q_core_shell * 2.0_DP * tpi
      END IF
      WRITE( ounit, '(1X,I0,1X,A,1X,A,1X,A,1X,I0,3(1X,ES24.16E3),2(1X,L1),1X,A)' ) &
        nt, TRIM( atm(nt) ), TRIM( upf(nt)%typ ), TRIM( psfile(nt) ), z_at, zv(nt), &
        q_core_tot, q_core_shell, upf(nt)%tpawp, upf(nt)%nlcc, TRIM( pseudo_dir )
    END DO
    WRITE( ounit, '(A)' ) '</Pseudopotential and Core Reconstruction>'

    WRITE( ounit, '(A)' ) '<PAW Core EDF Restoration>'
    WRITE( ounit, '(1X,I0)' ) n_edf_shells
    DO nt = 1, nsp
      z_at = aim_element_z( atm(nt) )
      IF ( z_at <= 0 ) z_at = NINT( upf(nt)%zmesh )
      q_core_tot = MAX( 0.0_DP, DBLE( z_at ) - zv(nt) )
      IF ( upf(nt)%tpawp .OR. upf(nt)%nlcc .OR. (q_core_tot > 1.0E-6_DP) ) THEN
        WRITE( ounit, '(1X,I0,1X,A,1X,ES24.16E3,1X,L1)' ) nt, TRIM( atm(nt) ), &
          q_core_tot, upf(nt)%tpawp
      END IF
    END DO
    WRITE( ounit, '(A)' ) '</PAW Core EDF Restoration>'

    WRITE( ounit, '(A)' ) '<AIM Grid Field Record>'
    WRITE( ounit, '(1X,I0,1X,A)' ) plot_num, TRIM( field_kind )
    WRITE( ounit, '(3(1X,I0))' ) nr1, nr2, nr3
    WRITE( ounit, '(1X,ES24.16E3)' ) q_int
    DO k = 1, nr3
      DO j = 1, nr2
        DO i = 1, nr1
          WRITE( ounit, '(1X,ES24.16E3)', ADVANCE='NO' ) field_full(i, j, k)
          IF ( MOD( i, 5 ) == 0 .OR. i == nr1 ) WRITE( ounit, * )
        END DO
      END DO
    END DO
    WRITE( ounit, '(A)' ) '</AIM Grid Field Record>'

    WRITE( ounit, '(A,/,1X,I0,/,A)' ) '<AIM Pair Density Unavailable>', 1, &
      '</AIM Pair Density Unavailable>'
    WRITE( ounit, '(A)' ) '<End of WFX File>'

    CLOSE( ounit )
#if defined(__AIM_H5)
    IF ( export_dir(LEN_TRIM(export_dir):LEN_TRIM(export_dir)) == '/' ) THEN
      WRITE( out_h5, '(A,A,"_",A,".h5")' ) TRIM( export_dir ), TRIM( prefix ), TRIM( tag_str )
      WRITE( out_aimh5, '(A,A,".aimh5")' ) TRIM( export_dir ), TRIM( prefix )
    ELSE
      WRITE( out_h5, '(A,"/",A,"_",A,".h5")' ) TRIM( export_dir ), TRIM( prefix ), TRIM( tag_str )
      WRITE( out_aimh5, '(A,"/",A,".aimh5")' ) TRIM( export_dir ), TRIM( prefix )
    END IF
    kw_str = MERGE( 'PLANE_WAVE PAW PERIODIC', 'PLANE_WAVE PERIODIC    ', okpaw )
    is_spinor_i = MERGE( 1_C_INT32_T, 0_C_INT32_T, noncolin )
    is_paw_i = MERGE( 1_C_INT32_T, 0_C_INT32_T, okpaw )
    nelec_h5 = MERGE( nelec + (z_atom_tot - z_val_tot), nelec, plot_num == 21 )

    ALLOCATE( xk_cart(3, MAX(1, nkstot)), et_ha(MAX(1, nbnd), MAX(1, nkstot)) )
    DO ik = 1, nkstot
      xk_cart(:, ik) = xk(:, ik) * tpiba
      et_ha(:, ik) = et(:, ik) * 0.5_DP
    END DO

    ALLOCATE( sp_syms(16*MAX(1,nsp)), sp_paths(512*MAX(1,nsp)), sp_names(256*MAX(1,nsp)) )
    ALLOCATE( sp_zv(MAX(1,nsp)), sp_qcore(MAX(1,nsp)), sp_ipaw(MAX(1,nsp)) )
    sp_syms = ' '
    sp_paths = ' '
    sp_names = ' '
    DO nt = 1, nsp
      z_at = aim_element_z( atm(nt) )
      IF ( z_at <= 0 ) z_at = NINT( upf(nt)%zmesh )
      sp_zv(nt) = zv(nt)
      sp_qcore(nt) = MAX( 0.0_DP, DBLE( z_at ) - zv(nt) )
      sp_ipaw(nt) = MERGE( 1_C_INT32_T, 0_C_INT32_T, upf(nt)%tpawp )
      DO s_idx = 1, MIN( 16, LEN_TRIM( atm(nt) ) )
        sp_syms((nt-1)*16 + s_idx) = atm(nt)(s_idx:s_idx)
      END DO
      DO s_idx = 1, MIN( 256, LEN_TRIM( psfile(nt) ) )
        sp_names((nt-1)*256 + s_idx) = psfile(nt)(s_idx:s_idx)
      END DO
      IF ( LEN_TRIM( pseudo_dir ) > 0 .AND. &
           pseudo_dir(LEN_TRIM(pseudo_dir):LEN_TRIM(pseudo_dir)) /= '/' ) THEN
        sp_path = TRIM( pseudo_dir ) // '/' // TRIM( psfile(nt) )
      ELSE
        sp_path = TRIM( pseudo_dir ) // TRIM( psfile(nt) )
      END IF
      DO s_idx = 1, MIN( 512, LEN_TRIM( sp_path ) )
        sp_paths((nt-1)*512 + s_idx) = sp_path(s_idx:s_idx)
      END DO
    END DO

    h5_rc = aim_qe_h5_export_c( &
      TRIM( out_h5 ) // C_NULL_CHAR, TRIM( out_wfx ) // C_NULL_CHAR, &
      TRIM( clean_title ) // C_NULL_CHAR, TRIM( kw_str ) // C_NULL_CHAR, &
      TRIM( model_str ) // C_NULL_CHAR, TRIM( field_kind ) // C_NULL_CHAR, &
      INT( plot_num, C_INT32_T ), INT( nat, C_INT32_T ), &
      REAL( atom_z, C_DOUBLE ), q_nuc, atom_xyz, lat_bohr, rec_bohr, omega, &
      tot_charge, nelec_h5, etot * 0.5_DP, ef * 0.5_DP, &
      ecutwfc * 0.5_DP, ecutwfc * dual * 0.5_DP, &
      INT( nspin, C_INT32_T ), is_spinor_i, is_paw_i, &
      INT( nkstot, C_INT32_T ), INT( nbnd, C_INT32_T ), &
      xk_cart, wk, wg, et_ha, &
      INT( nsp, C_INT32_T ), sp_syms, 16_C_INT32_T, sp_paths, 512_C_INT32_T, &
      sp_names, 256_C_INT32_T, sp_zv, sp_qcore, sp_ipaw, &
      INT( nr1, C_INT32_T ), INT( nr2, C_INT32_T ), INT( nr3, C_INT32_T ), &
      INT( nr1x, C_INT32_T ), INT( nr2x, C_INT32_T ), INT( nr3x, C_INT32_T ), &
      q_int, field_full )

    h5_rc = aim_qe_h5_export_c( &
      TRIM( out_aimh5 ) // C_NULL_CHAR, TRIM( out_wfx ) // C_NULL_CHAR, &
      TRIM( clean_title ) // C_NULL_CHAR, TRIM( kw_str ) // C_NULL_CHAR, &
      TRIM( model_str ) // C_NULL_CHAR, TRIM( field_kind ) // C_NULL_CHAR, &
      INT( plot_num, C_INT32_T ), INT( nat, C_INT32_T ), &
      REAL( atom_z, C_DOUBLE ), q_nuc, atom_xyz, lat_bohr, rec_bohr, omega, &
      tot_charge, nelec_h5, etot * 0.5_DP, ef * 0.5_DP, &
      ecutwfc * 0.5_DP, ecutwfc * dual * 0.5_DP, &
      INT( nspin, C_INT32_T ), is_spinor_i, is_paw_i, &
      INT( nkstot, C_INT32_T ), INT( nbnd, C_INT32_T ), &
      xk_cart, wk, wg, et_ha, &
      INT( nsp, C_INT32_T ), sp_syms, 16_C_INT32_T, sp_paths, 512_C_INT32_T, &
      sp_names, 256_C_INT32_T, sp_zv, sp_qcore, sp_ipaw, &
      INT( nr1, C_INT32_T ), INT( nr2, C_INT32_T ), INT( nr3, C_INT32_T ), &
      INT( nr1x, C_INT32_T ), INT( nr2x, C_INT32_T ), INT( nr3x, C_INT32_T ), &
      q_int, field_full )

    DEALLOCATE( xk_cart, et_ha, sp_syms, sp_paths, sp_names, sp_zv, sp_qcore, sp_ipaw )
#endif
    DEALLOCATE( atom_z, atom_xyz, q_nuc )
  END SUBROUTINE aim_export_field_wfx

END MODULE aim_wfx_export
