!
! Copyright (C) 2026 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!----------------------------------------------------------------------------
MODULE aim_pp_export
  !--------------------------------------------------------------------------
  !! Post-processing AIM field-record dispatch for pseudo (plot_num=0),
  !! PAW valence (plot_num=17), and PAW all-electron total (plot_num=21) densities.
  !
  USE kinds, ONLY : DP
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: aim_pp_dispatch_export

CONTAINS

  !--------------------------------------------------------------------------
  SUBROUTINE aim_pp_dispatch_export( plot_num, field_full, nr1x, nr2x, nr3x, &
                                     nr1, nr2, nr3 )
    !------------------------------------------------------------------------
    USE aim_wfx_export, ONLY : aim_export_field_wfx
    USE io_global,      ONLY : ionode
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: plot_num, nr1x, nr2x, nr3x, nr1, nr2, nr3
    REAL(DP), INTENT(IN) :: field_full( nr1x, nr2x, nr3x )

    IF ( .NOT. ionode ) RETURN
    IF ( plot_num == 0 .OR. plot_num == 17 .OR. plot_num == 21 ) THEN
      CALL aim_export_field_wfx( plot_num, field_full, nr1x, nr2x, nr3x, &
                                 nr1, nr2, nr3 )
    END IF
  END SUBROUTINE aim_pp_dispatch_export

END MODULE aim_pp_export
