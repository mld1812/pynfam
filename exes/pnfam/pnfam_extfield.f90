!------------------------------------------------------------------------------
!> This module contains routines for computing matrix elements of
!> charge-changing external fields in single-particle configuration space and
!> storing the properties of the external field in pnfam's type_extfield.
!>
!> @authors M.T. Mustonen and T. Shafer, UNC Chapel Hill, 2013-15
!> @authors E.M. Ney, UNC Chapel Hill, 2018-
!------------------------------------------------------------------------------
module pnfam_extfield
    use pnfam_logger
    use pnfam_constants, only : pi
    implicit none
    private
 
    integer,  parameter :: dp = kind(1d0)

    ! Small-kF cutoff for the DME radial integrals I2, K1. Both carry a 1/kF^2
    ! prefactor multiplying a log whose leading term analytically cancels it as
    ! kF -> 0; in floating point that cancellation is inexact and the residual
    ! rounding error gets amplified into garbage (and an outright 0/0 -> NaN at
    ! kF = 0, which HFBTHO grids do reach out in the vacuum tail where rho
    ! underflows). Below this cutoff the Taylor series is used instead.
    real(dp), parameter :: kf_small = 1.0e-3_dp

    character(len=1), dimension(0:1), parameter :: cbeta = (/'+', '-'/)
 
    public :: init_external_field
    public :: number_crossterms
    public :: setup_crossterms
    public :: init_fam_mapping
    public :: deallocate_extfield
    public :: deallocate_crossterms
    public :: set_use_2bc
    public :: init_pairing_mapping
    public :: tbc_nmlda_da1
    public :: dme_exc
    public :: forbidden_2bc_rsL
    public :: forbidden_2bc_PS0
    public :: dme_axial_2
 
 contains
 
    !----------------------------------------------------------------------------
    ! Take in a label and K-projection and create an external_field type.
    ! This is a more consolidated routine than previously: now we assign the
    ! various quantities and ALSO set up the FAM s.p. matrix itself. It is
    ! accessible via op%mat%elem (cf. f%elem previously).
    !----------------------------------------------------------------------------
    subroutine init_external_field(beta_type, label, k, op, use_2bc)
       use pnfam_constants, only : translate_uppercase, get_timer
       use type_extfield
       use pnfam_extfield_2bc_fast, only : fast_2bc_extfield
       use pnfam_extfield_2bc, only : contact_2bc_pairing
       use type_extfield_2bc, only : init_extfield_2bc_type, use_p, c3, c4p14, cd, regulated
       implicit none
 
       character(len=1),     intent(in)    :: beta_type
       character(len=*),     intent(in)    :: label
       integer,              intent(in)    :: k
       type(external_field), intent(inout) :: op
       integer, optional, intent(in) :: use_2bc
       real(dp) :: time1
       character(len=200) :: st
 
       ! Operator label
       op%label = trim(label)
       call translate_uppercase(op%label)
 
       ! Beta minus
       if (trim(beta_type) == '-') then
          op%beta_minus = .true.
       else if (trim(beta_type) == '+') then
          op%beta_minus = .false.
       else
          call error_unknown_operator('beta_type='//trim(beta_type))
       end if
 
       ! Parity
       select case (op%label)
          ! Allowed decays
          case ('F', 'GT')
             op%parity_even = .true.
          ! Forbidden decays
          case ('RS0', 'RS1', 'RS2', 'R', 'P', 'PS0', 'RS0I', 'RI', 'RS1I')
             op%parity_even = .false.
          case default
             call error_unknown_operator(trim(op%label))
       end select
 
       ! Angular momentum projection
       op%k = k
 
       ! Rank (needed for rotational energy correction)
       select case (op%label)
          case ('F', 'RS0', 'PS0', 'RS0I')
             op%rank = 0
          case ('GT', 'R', 'P', 'RS1', 'RI', 'RS1I')
             op%rank = 1
          case ('RS2')
             op%rank = 2
          case default
             call writelog(" ERROR: Rank not implemented for the operator")
             call writelog(" This should not happen, fix it in extfield.f90")
             call abort
       end select
 
       ! Two body currents
       op%use_2bc = 0
       if (present(use_2bc)) then
          call set_use_2bc(op, use_2bc)
       end if
 
       ! Matrix structure
       !   - 1 body GT is (f_pn, 0; 0, 0)
       !   - 2 body currents: Add blockmatrices for the pairing fields, (f_pn, Delta(+)_pn; -Delta(-)_pn, 0)
       call init_fam_mapping(op)
       if (op%use_2bc(3) > 1 .and. has_full_2bc(op)) then ! Delta needed if 2 or 3
          call init_pairing_mapping(op)
       end if
 
       call ext_field_operator(op)

       ! Full two-body current for P, PS0 and the spin-dipole operators. It is calculated here every time,
       ! also for the cross terms. (For GT, the calculation is started in setup_extfield)
       if (has_full_2bc(op) .and. op%label /= 'GT') then
          time1 = get_timer()
          if (op%label(1:2) == 'RS') then
             call init_extfield_2bc_type(.false.)
             call fast_2bc_extfield(op, use_p, c3, c4p14, op%use_2bc(6)==5, calculate_I1111_r(), cd)
             if (op%use_2bc(3) > 1 .and. .not. regulated(2)) call contact_2bc_pairing(op, calculate_I1111_r())
          else
             call fast_2bc_extfield(op, .false.)
          end if
          write(st,'(3A,F9.3)') "  * Full two-body current for the operator ", trim(op%label), &
             ", wall time (s): ", get_timer()-time1
          call writelog(st)
       end if
 
    end subroutine init_external_field

    !----------------------------------------------------------------------------
    ! Is the two-body part of this operator the full one, contracted with the density
    ! matrices (true), or is it an approximation or not included (false)?
    !----------------------------------------------------------------------------
    pure logical function has_full_2bc(op)
       use type_extfield
       implicit none
       type(external_field), intent(in) :: op
       select case (op%label)
          case ('GT');  has_full_2bc = (op%use_2bc(2) == 1)
          case ('P');   has_full_2bc = (op%use_2bc(4) == 3)
          case ('PS0'); has_full_2bc = (op%use_2bc(5) == 3)
          case ('RS0','RS1','RS2','RS0I','RS1I'); has_full_2bc = (op%use_2bc(6) >= 4)
          case default; has_full_2bc = .false.
       end select
    end function has_full_2bc
 
    subroutine ext_field_operator(op)
       use iso_fortran_env, only : error_unit
       use type_extfield
       use type_blockmatrix, only : nb, db, isstart
       use hfb_solution, only : nl, ns, nghl, wf, wfdr, wfdz, y, z
       use hfb_solution, only : hfb_density_coord, nr, nz, npar
       use type_extfield_2bc, only : caux, cd, init_extfield_2bc_type
       use pnfam_constants, only : IT_NEUTRON, IT_PROTON
       ! DME Direct
       !use type_extfield_2bc, only : c3
       !use pnfam_constants, only : Mpi, hbarc
       !use hfb_solution, only : d2rho, drrho, dzrho, get_wf_2nd_derivs
 
       implicit none
       type(external_field), intent(inout) :: op
 
       ! These are assigned from the operator
       integer :: K
       logical :: pty, lpr
       character(len=80) :: label
 
       integer :: ipt, i1, i2, ix1, ix2, ibx1, ibx2, nd1, nd2
       integer :: xl1, xl2, xs1, xs2
       real(dp), dimension(nghl) :: wf_1, wf_2, dr_wf_2, dz_wf_2, dr_wf_1, dz_wf_1, r
       real(dp), dimension(nghl) :: rho_fac, rhon, rhop
       real(dp), dimension(nghl) :: correction_2bc_vector, correction_2bc_axial_charge, correction_2bc_rsL, I_func
       ! DME Direct
       !real(dp), dimension(nghl) :: d2z_wf_1, d2r_wf_1, drz_wf_1
       !real(dp), dimension(nghl) :: d2z_wf_2, d2r_wf_2, drz_wf_2
       !real(dp), dimension(nghl) :: r0
       !real(dp) :: dme_c1, me, pre
 
       integer :: debug=0
       ! Define r(:) = 1/(1/rho)
       r(:) = 1.0_dp/y(:)
 
       ! Quantities taken from the operator
       K = op%k
       pty = op%parity_even
       label = op%label
 
       ! Basic tests
       call assert_parity(label=label, pty=pty)
       call assert_K_in_range(label=label, K=K)
 
       ! Compute contact term (sigma tau rho) and/or NM+LDA (sigma tau F(rho))
       rho_fac = 1.0_dp
       if (op%use_2bc(2) /= 0 .and. label == 'GT') then !11/5/23: only work this out if we're looking at GT operator.
          call init_extfield_2bc_type(.false.)
          rho_fac = 0; rhon = 0; rhop = 0
          call hfb_density_coord(IT_NEUTRON,rhon)
          call hfb_density_coord(IT_PROTON, rhop)
 
          ! DME direct
          !dme_c1 = -(caux*4.0_dp*c3)!*((hbarc*hbarc)/(Mpi*Mpi))
          !r0 = 0
          !r0 = rhon + rhop ! N2LO
          !r0 = r0 + (d2rho(:,IT_NEUTRON)+d2rho(:,IT_PROTON))*(hbarc*hbarc)/(Mpi*Mpi) ! N4LO
 
          ! Contact term (same for SNM, ASNM, DME, Full-TBC)
          rho_fac = (caux*2.0_dp*cd)*(rhon + rhop)
          if (op%use_2bc(2) == 2) then
             ! Symmetric nuclear matter calculation at P=0
             rho_fac = rho_fac + tbc_nmlda_da1(rhon, rhop, 0.0_dp, .true.)
          else if (op%use_2bc(2) == 3) then
             ! Asymmetric nuclear matter calculation at P=0
             rho_fac = rho_fac + tbc_nmlda_da1(rhon, rhop, 0.0_dp, .false.)
          else if (op%use_2bc(2) == 4 .or. op%use_2bc(2) == 5) then
             ! DME exchange term
             rho_fac = rho_fac + dme_exc()
          else if (op%use_2bc(2) == 6) then
             ! sigma(q.J^S) piece of the O(q)
             ! spin-current current, which reduces to -G4*(div J^S)*sigma
             rho_fac = rho_fac  + dme_spin_current_gt()
          end if
       end if
       ! November 2024: Test out using the I function with R, RS0, RS1. Calculate I_func if we're using one of these operators
       if (label == 'RS0I' .or. label == 'RI' .or. label == 'RS1I') then
        I_func = calculate_I1111_r()
       end if

       ! 3/7/24 Need to call init_extfield_2bc_type to initialize those variables when label = rsL and two body current mode is active
       if (op%use_2bc(6) > 0 .and. (label == 'RS0' .or. label == 'RS1' .or. label == 'RS2' .or. label == 'RS0I' .or. label == 'RS1I')) then
          call init_extfield_2bc_type(.false.)
          !12/5/24 Call forbidden_2bc_rsL here
          correction_2bc_rsL = forbidden_2bc_rsL(op%use_2bc(6))
          ! Full two-body current: here the correction is only the contact term of the mean field. The rest is
          ! added in init_external_field.
          if (has_full_2bc(op)) then
             if (op%use_2bc(3) == 2) correction_2bc_rsL = 0                         ! No mean field
             if (op%use_2bc(1) == 2) correction_2bc_rsL = 1 + correction_2bc_rsL    ! No 1-body part
          end if
       end if
       ! If the digit for P or PS0 is 3 (full two-body current), there is no density-dependent factor.
       ! The two-body part is added in init_external_field.
       correction_2bc_vector = 0
       correction_2bc_axial_charge = 0
       !12/4/24 Calling forbidden 2bc functions just once instead of multiple times.
       if (label == 'P') then
        if (op%use_2bc(4) == 1) then
            correction_2bc_vector = forbidden_2bc_P()
        else if (op%use_2bc(4) == 2) then
            correction_2bc_vector = dme_vector()
        endif
       else if (label == 'PS0') then
        if (op%use_2bc(5) == 1) then
            correction_2bc_axial_charge = forbidden_2bc_PS0()
        else if (op%use_2bc(5) == 2) then
            correction_2bc_axial_charge = dme_axial_2()
        endif
       endif
       ! Loop over the FAM block structure to do the calculation
       ipt = 0; op%mat%elem(:) = 0
       do ibx1 = 1, nb
 
          ! Determine the range of particle indices in this block
          ibx2 = op%mat%ir2c(ibx1)
          if (ibx2 == 0) cycle
 
          nd1 = db(ibx1) ; nd2 = db(ibx2) !number of basis states in the blocks ibx1, ibx2.
          if (nd1 == 0 .or. nd2 == 0) cycle
 
          do i2=1, nd2 !loop over basis states in the block ibx2. 
             ! Calculate the true index of the state |2>
             ix2 = i2 + isstart(ibx2) - 1 !correctly index the basis state by adding the index of the first state in block ibx2.
 
             ! Wave functions
             wf_2 = wf(:,ix2) !get the wavefunction data from wf, along with derivatives.
             dr_wf_2 = wfdr(:,ix2)
             dz_wf_2 = wfdz(:,ix2)
 
             ! Quantum numbers
             xl2 = nl(ix2);  xs2 = ns(ix2) !get l and s quantum numbers of the wavefunction.
 
             do i1=1, nd1 !loop over basis states in block ibx1.
                ! Calculate the true index of the state <1|
                ix1 = i1 + isstart(ibx1) - 1 !correctly index as above.
 
                ! Wave functions
                wf_1 = wf(:,ix1)
                dr_wf_1 = wfdr(:,ix1)
                dz_wf_1 = wfdz(:,ix1)
 
                ! Quantum numbers
                xl1 = nl(ix1);  xs1 = ns(ix1)
 
                ! Matrix element identifier
                ipt = ipt + 1
 
                !----------------------------------------------------------------
                ! Definition of the various external field s.p. operators
                !----------------------------------------------------------------
                select case (label)
 
                   ! Unknown operator
                   ! ------------------------------
                   case default
                      call error_unknown_operator(trim(label))
 
 
                   ! Fermi (1)
                   ! ------------------------------
                   case ('F')
                      if ((xl1 == xl2) .and. (xs1 == xs2)) then
                         op%mat%elem(ipt) = dot_product(wf_1(:), wf_2(:)) !just take dot product of the wavefunctions.
                      end if
 
 
                   ! Gamow-Teller (sigma_K)
                   ! ------------------------------
                   case ('GT')
                      lpr = .false.
                      select case (K)
                         case (0)
                            if ((xl1 == xl2) .and. (xs1 == xs2)) then
                               op%mat%elem(ipt) = xs1*dot_product(wf_1(:), rho_fac(:)*wf_2(:))
                               lpr = .true.
                            end if
                         case (1,-1)
                            if ((xl1 == xl2) .and. (xs1 == xs2 + 2*K)) then
                               op%mat%elem(ipt) = -K*sqrt(2.0_dp)*dot_product(wf_1(:), rho_fac(:)*wf_2(:))
                               lpr = .true.
                            end if
                      end select
 
                      !! Gamow-Teller 2BC DME ((sigma.Del)Del(rho + Del^2 rho/m^2)) - IBP twice
                      !! ------------------------------
                      !if (op%use_2bc(2) == 4) then
                      !   me = 0
                      !   call get_wf_2nd_derivs(ix2, d2z_wf_2, d2r_wf_2, drz_wf_2)
                      !   call get_wf_2nd_derivs(ix1, d2z_wf_1, d2r_wf_1, drz_wf_1)
                      !   select case (K)
                      !      case (0)
                      !         pre = dme_c1
                      !         if ((xl1 == xl2) .and. (xs1 == xs2)) then ! Sz
                      !            me = xs1*pre*sum((d2z_wf_1*wf_2 + wf_1*d2z_wf_2 + 2.0_dp*dz_wf_1*dz_wf_2)*r0)
                      !            op%mat%elem(ipt) = op%mat%elem(ipt) + me
                      !         else if (((xl1 == xl2 - 1) .and. (xs1 == xs2 + 2)) .or. &
                      !                  ((xl1 == xl2 + 1) .and. (xs1 == xs2 - 2))) then ! S+ or S-
                      !            me = pre*sum((drz_wf_1*wf_2 + wf_1*drz_wf_2 + dr_wf_1*dz_wf_2 + dz_wf_1*dr_wf_2 &
                      !                          + y*(dz_wf_1*wf_2 + wf_1*dz_wf_2))*r0)
                      !            op%mat%elem(ipt) = op%mat%elem(ipt) + me
                      !         end if
 
                      !      case (1,-1)
                      !         pre = -K*0.5_dp*sqrt(2.0_dp)*dme_c1
                      !         if ((xl1 == xl2 + K) .and. (xs1 == xs2)) then ! Sz
                      !            me = xs1*pre*sum((drz_wf_1*wf_2 + wf_1*drz_wf_2 + dr_wf_1*dz_wf_2 + dz_wf_1*dr_wf_2 &
                      !                              + y*(dz_wf_1*wf_2 + wf_1*dz_wf_2))*r0)
                      !            op%mat%elem(ipt) = op%mat%elem(ipt) + me
                      !         else if ((xl1 == xl2 + K - 1) .and. (xs1 == xs2 + 2)) then ! S+
                      !            me = pre*sum((d2r_wf_1*wf_2 + wf_1*d2r_wf_2 + 2.0_dp*dr_wf_1*dr_wf_2 &
                      !                          + (2 - K)*y*(dr_wf_1*wf_2 + wf_1*dr_wf_2))*r0)
                      !            op%mat%elem(ipt) = op%mat%elem(ipt) + me
                      !         else if ((xl1 == xl2 + K + 1) .and. (xs1 == xs2 - 2)) then ! S-
                      !            me = pre*sum((d2r_wf_1*wf_2 + wf_1*d2r_wf_2 + 2.0_dp*dr_wf_1*dr_wf_2 &
                      !                          + (2 + K)*y*(dr_wf_1*wf_2 + wf_1*dr_wf_2))*r0)
                      !            op%mat%elem(ipt) = op%mat%elem(ipt) + me
                      !         end if
 
                      !   end select
                      !end if
 
                      if (lpr.and.debug<0) then
                      write(*,'(L2,2x,3i4,2x,1e30.20, " |O: ", 2i3, " |L: ", 2i3, " |s: ", 2i3, " |r: ", 2i3, " |z: ", 2i3,&
                          &" |p: ", 2i3, " |diff_O,L,S,P: ",4i3)') (op%mat%ir2c(ibx1) == ibx2), &
                      & ix1, ix2, ipt, op%mat%elem(ipt), 2*xl1+xs1, 2*xl2+xs2, xl1, xl2, xs1, xs2, nr(ix1), nr(ix2),nz(ix1), nz(ix2), &
                      & npar(ix1), npar(ix2),  2*xl1+xs1-(2*xl2+xs2), xl1-xl2, xs1-xs2, npar(ix1)-npar(ix2)
                      end if
 
 
                   ! R (Sqrt(4\pi/3)*rY_1K = r_K)
                   ! ------------------------------
                   case ('R')
                      select case (K)
                         case (0)
                            if ((xl1 == xl2) .and. (xs1 == xs2)) then
                               op%mat%elem(ipt) = dot_product(wf_1(:), z(:)*wf_2(:)) !element multiply wavefunction 2
                            end if
                         case (1,-1)
                            if ((xl1 == xl2 + K) .and. (xs1 == xs2)) then
                               op%mat%elem(ipt) = -K/sqrt(2.0_dp)*dot_product(wf_1(:), r(:)*wf_2(:)) !element-multiply wavefunction 2 by the radius. 
                            end if
                      end select
 
                    case ('RI') ! 11/11/24: Try experimenting with using the full expression for I(1,1,1,1; r).
                        select case (K)
                           case (0)
                              if ((xl1 == xl2) .and. (xs1 == xs2)) then
                                 op%mat%elem(ipt) = dot_product(I_func(:) * wf_1(:), z(:)*wf_2(:)) !element multiply wavefunction 2
                              end if
                           case (1,-1)
                              if ((xl1 == xl2 + K) .and. (xs1 == xs2)) then
                                 op%mat%elem(ipt) = -K/sqrt(2.0_dp)*dot_product(I_func(:) * wf_1(:), r(:)*wf_2(:)) !element-multiply wavefunction 2 by the radius. 
                              end if
                        end select
                   ! P (p_K/i)
                   ! ------------------------------
                   case ('P')
 
                      select case (K)
                         case (0)
                            if ((xl1 == xl2) .and. (xs1 == xs2)) then
                               if (op%use_2bc(1) == 0 .or. op%use_2bc(4) == 0) then !just 1 body.
                                  op%mat%elem(ipt) = -dot_product(wf_1(:), dz_wf_2(:)) !derivative of wavefunction 2 in z direction.
                               else if (op%use_2bc(1) == 1) then !1 body and 2 body.
                                  op%mat%elem(ipt) = -dot_product(wf_1(:) * (1 + correction_2bc_vector(:)), dz_wf_2(:)) 
                               else if (op%use_2bc(1) == 2) then !just 2 body.
                                  op%mat%elem(ipt) = -dot_product(wf_1(:) * correction_2bc_vector(:), dz_wf_2(:)) 
                               end if
                            end if
                         case (1,-1)
                            if ((xl1 == xl2 + K) .and. (xs1 == xs2)) then
                               if (op%use_2bc(1) == 0 .or. op%use_2bc(4) == 0) then !just 1 body.
                                  op%mat%elem(ipt) = K/sqrt(2.0_dp) * (dot_product(wf_1(:), dr_wf_2(:))   &
                                  - K*xl2 * dot_product(wf_1(:), y(:)*wf_2(:))) !radial and angular components of gradient. y corresponds to 1/r. 
                               else if (op%use_2bc(1) == 1) then !1 body and 2 body.
                                  op%mat%elem(ipt) = K/sqrt(2.0_dp)* (dot_product(wf_1(:) * (1.0_dp + correction_2bc_vector(:)) , dr_wf_2(:))   &
                                  - K*xl2*dot_product(wf_1(:) * (1.0_dp + correction_2bc_vector(:)), y(:)*wf_2(:)))
                               else if (op%use_2bc(1) == 2) then !just 2 body.
                                  op%mat%elem(ipt) = K/sqrt(2.0_dp)*(dot_product(wf_1(:) * correction_2bc_vector(:), dr_wf_2(:))   &
                                  - K*xl2*dot_product(wf_1(:) * correction_2bc_vector(:), y(:)*wf_2(:))) 
                               end if
                            end if
                         end select
 
 
                   ! RS0 ([rY_1 x sigma]_00/Y_00)
                   ! ------------------------------
                   case ('RS0')
                      if ((xl1 == xl2) .and. (xs1 == xs2)) then
                         if (op%use_2bc(6) > 0) then 
                            op%mat%elem(ipt) = -xs1*dot_product(wf_1(:) * (1.0_dp - correction_2bc_rsL), z(:)*wf_2(:))
                         else
                            op%mat%elem(ipt) = -xs1*dot_product(wf_1(:), z(:)*wf_2(:))
                         end if
                      else if ((xl1 == xl2 + 1) .and. (xs1 == xs2 - 2)) then
                         if (op%use_2bc(6) > 0) then 
                            op%mat%elem(ipt) = -dot_product(wf_1(:) * (1.0_dp - correction_2bc_rsL), r(:)*wf_2(:))
                         else
                            op%mat%elem(ipt) = -dot_product(wf_1(:), r(:)*wf_2(:))
                         end if
                      else if ((xl1 == xl2 - 1) .and. (xs1 == xs2 + 2)) then
                         if (op%use_2bc(6) > 0) then 
                            op%mat%elem(ipt) = -dot_product(wf_1(:) * (1.0_dp - correction_2bc_rsL), r(:)*wf_2(:))
                         else
                            op%mat%elem(ipt) = -dot_product(wf_1(:), r(:)*wf_2(:))
                         end if
                      end if
 
                    case ('RS0I') !RS0 with I(1,1,1,1) function. Element-multiply the I function.
                        if ((xl1 == xl2) .and. (xs1 == xs2)) then
                           if (op%use_2bc(6) > 0) then 
                              op%mat%elem(ipt) = -xs1*dot_product(I_func(:) * wf_1(:) * (1.0_dp - correction_2bc_rsL), z(:)*wf_2(:))
                           else
                              op%mat%elem(ipt) = -xs1*dot_product(I_func(:) * wf_1(:), z(:)*wf_2(:))
                           end if
                        else if ((xl1 == xl2 + 1) .and. (xs1 == xs2 - 2)) then
                           if (op%use_2bc(6) > 0) then 
                              op%mat%elem(ipt) = -dot_product(I_func(:) * wf_1(:) * (1.0_dp - correction_2bc_rsL), r(:)*wf_2(:))
                           else
                              op%mat%elem(ipt) = -dot_product(I_func(:) * wf_1(:), r(:)*wf_2(:))
                           end if
                        else if ((xl1 == xl2 - 1) .and. (xs1 == xs2 + 2)) then
                           if (op%use_2bc(6) > 0) then 
                              op%mat%elem(ipt) = -dot_product(I_func(:) * wf_1(:) * (1.0_dp - correction_2bc_rsL), r(:)*wf_2(:))
                           else
                              op%mat%elem(ipt) = -dot_product(I_func(:) * wf_1(:), r(:)*wf_2(:))
                           end if
                        end if
 
                   ! RS1 ([rY_1 x sigma]_1K/Y_00)
                   ! ------------------------------
                   case ('rs1','RS1')
                      select case (K)
                         case (0)
                            if ((xl1 == xl2 - 1) .and. (xs1 == xs2 + 2)) then
                               if (op%use_2bc(6) > 0) then
                                  op%mat%elem(ipt) = sqrt(3.0_dp/2.0_dp)*dot_product(wf_1(:) * (1.0_dp - correction_2bc_rsL),r(:)*wf_2(:))
                               else
                                  op%mat%elem(ipt) = sqrt(3.0_dp/2.0_dp)*dot_product(wf_1(:),r(:)*wf_2(:))
                               end if
                            else if ((xl1 == xl2 + 1) .and. (xs1 == xs2 - 2)) then
                               if (op%use_2bc(6) > 0) then
                                  op%mat%elem(ipt) = -sqrt(3.0_dp/2.0_dp)*dot_product(wf_1(:)* (1.0_dp - correction_2bc_rsL),r(:)*wf_2(:))
                               else
                                  op%mat%elem(ipt) = -sqrt(3.0_dp/2.0_dp)*dot_product(wf_1(:),r(:)*wf_2(:))
                               end if 
                            end if
                         case (1,-1)
                            if ((xl1 == xl2) .and. (xs1 == xs2 + 2*K)) then
                               if (op%use_2bc(6) > 0) then
                                  op%mat%elem(ipt) = sqrt(3.0_dp)*dot_product(wf_1(:)* (1.0_dp - correction_2bc_rsL),z(:)*wf_2(:))
                               else
                                  op%mat%elem(ipt) = sqrt(3.0_dp)*dot_product(wf_1(:), z(:)*wf_2(:))
                               end if
                            else if ((xl1 == xl2 + K) .and. (xs1 == xs2)) then
                               if (op%use_2bc(6) > 0) then
                                  op%mat%elem(ipt) = -xs1*sqrt(3.0_dp)/2.0_dp*dot_product(wf_1(:)* (1.0_dp - correction_2bc_rsL),r(:)*wf_2(:))
                               else
                                  op%mat%elem(ipt) = -xs1*sqrt(3.0_dp)/2.0_dp*dot_product(wf_1(:), r(:)*wf_2(:))
                               end if
                            end if
                      end select

                    case ('RS1I','rs1I') !RS1 with I(1,1,1,1) function. Element-multiply the I function
                        select case (K)
                           case (0)
                              if ((xl1 == xl2 - 1) .and. (xs1 == xs2 + 2)) then
                                 if (op%use_2bc(6) > 0) then
                                    op%mat%elem(ipt) = sqrt(3.0_dp/2.0_dp)*dot_product(I_func(:) * wf_1(:) * (1.0_dp - correction_2bc_rsL),r(:)*wf_2(:))
                                 else
                                    op%mat%elem(ipt) = sqrt(3.0_dp/2.0_dp)*dot_product(I_func(:) * wf_1(:),r(:)*wf_2(:))
                                 end if
                              else if ((xl1 == xl2 + 1) .and. (xs1 == xs2 - 2)) then
                                 if (op%use_2bc(6) > 0) then
                                    op%mat%elem(ipt) = -sqrt(3.0_dp/2.0_dp)*dot_product(I_func(:) * wf_1(:)* (1.0_dp - correction_2bc_rsL),r(:)*wf_2(:))
                                 else
                                    op%mat%elem(ipt) = -sqrt(3.0_dp/2.0_dp)*dot_product(I_func(:) * wf_1(:),r(:)*wf_2(:))
                                 end if 
                              end if
                           case (1,-1)
                              if ((xl1 == xl2) .and. (xs1 == xs2 + 2*K)) then
                                 if (op%use_2bc(6) > 0) then
                                    op%mat%elem(ipt) = sqrt(3.0_dp)*dot_product(I_func(:) * wf_1(:)* (1.0_dp - correction_2bc_rsL),z(:)*wf_2(:))
                                 else
                                    op%mat%elem(ipt) = sqrt(3.0_dp)*dot_product(I_func(:) * wf_1(:), z(:)*wf_2(:))
                                 end if
                              else if ((xl1 == xl2 + K) .and. (xs1 == xs2)) then
                                 if (op%use_2bc(6) > 0) then
                                    op%mat%elem(ipt) = -xs1*sqrt(3.0_dp)/2.0_dp*dot_product(I_func(:) * wf_1(:)* (1.0_dp - correction_2bc_rsL),r(:)*wf_2(:))
                                 else
                                    op%mat%elem(ipt) = -xs1*sqrt(3.0_dp)/2.0_dp*dot_product(I_func(:) * wf_1(:), r(:)*wf_2(:))
                                 end if
                              end if
                        end select
 
                   ! RS2 ([rY_1 x sigma]_2K/Y_00)
                   ! ------------------------------
                   case ('RS2')
                      select case (K)
                         case (0)
                            if ((xl1 == xl2) .and. (xs1 == xs2)) then
                               if (op%use_2bc(6) > 0) then
                                  op%mat%elem(ipt) = xs1*sqrt(2.0_dp)*dot_product(wf_1(:) * (1.0_dp - correction_2bc_rsL), z(:)*wf_2(:))
                               else
                                  op%mat%elem(ipt) = xs1*sqrt(2.0_dp)*dot_product(wf_1(:), z(:)*wf_2(:))
                               end if 
                            else if ((xl1 == xl2 + 1) .and. (xs1 == xs2 - 2)) then
                               if (op%use_2bc(6) > 0) then
                                  op%mat%elem(ipt) = -1/sqrt(2.0_dp)*dot_product(wf_1(:) * (1.0_dp - correction_2bc_rsL), r(:)*wf_2(:))
                               else
                                  op%mat%elem(ipt) = -1/sqrt(2.0_dp)*dot_product(wf_1(:), r(:)*wf_2(:))
                               end if 
                            else if ((xl1 == xl2 - 1) .and. (xs1 == xs2 + 2)) then
                               if (op%use_2bc(6) > 0) then
                                  op%mat%elem(ipt) = -1/sqrt(2.0_dp)*dot_product(wf_1(:) * (1.0_dp - correction_2bc_rsL), r(:)*wf_2(:))
                               else
                                  op%mat%elem(ipt) = -1/sqrt(2.0_dp)*dot_product(wf_1(:), r(:)*wf_2(:))
                               end if
                            end if
                         case (1,-1)
                            if ((xl1 == xl2) .and. (xs1 == xs2 + 2*K)) then
                               if (op%use_2bc(6) > 0) then
                                  op%mat%elem(ipt) = -K*sqrt(3.0_dp)*dot_product(wf_1(:) * (1.0_dp - correction_2bc_rsL), z(:)*wf_2(:))
                               else
                                  op%mat%elem(ipt) = -K*sqrt(3.0_dp)*dot_product(wf_1(:), z(:)*wf_2(:))
                               end if
                            else if ((xl1 == xl2 + K) .and. (xs1 == xs2)) then
                               if (op%use_2bc(6) > 0) then
                                  op%mat%elem(ipt) = -K*xs1*sqrt(3.0_dp)/2.0_dp*dot_product(wf_1(:) * (1.0_dp - correction_2bc_rsL), r(:)*wf_2(:))
                               else
                                  op%mat%elem(ipt) = -K*xs1*sqrt(3.0_dp)/2.0_dp*dot_product(wf_1(:), r(:)*wf_2(:))
                               end if
                            end if
                         case (2,-2)
                            if ((xl1 == xl2 + K/2) .and. (xs1 == xs2 + K)) then
                               if (op%use_2bc(6) > 0) then
                                  op%mat%elem(ipt) = sqrt(3.0_dp)*dot_product(wf_1(:) * (1.0_dp - correction_2bc_rsL), r(:)*wf_2(:))
                               else
                                  op%mat%elem(ipt) = sqrt(3.0_dp)*dot_product(wf_1(:), r(:)*wf_2(:))
                               end if 
                            end if
                      end select
 
 
                      ! PS0 (p.sigma/i)
                      ! ----------------------------------------
                      case ('PS0')
                         if ((xl1 == xl2) .and. (xs1 == xs2)) then
                            if (op%use_2bc(1) == 0 .or. op%use_2bc(5) == 0) then !just one body
                               op%mat%elem(ipt) = -xs1*dot_product(wf_1(:), dz_wf_2(:))
                            else if (op%use_2bc(1) == 1) then !1bc + 2bc
                               op%mat%elem(ipt) = -xs1*dot_product(wf_1(:) * (1 + correction_2bc_axial_charge(:)), dz_wf_2(:))
                            else if (op%use_2bc(1) == 2) then !just 2bc
                               op%mat%elem(ipt) = -xs1*dot_product(wf_1(:) * correction_2bc_axial_charge(:), dz_wf_2(:))
                            end if
                         else if ((xl1 == xl2 - 1) .and. (xs1 == xs2 + 2)) then
                            if (op%use_2bc(1) == 0 .or. op%use_2bc(5) == 0) then !just one body
                               op%mat%elem(ipt) = -dot_product(wf_1(:), dr_wf_2(:))      &
                                   - xl2*dot_product(wf_1(:), y(:)*wf_2(:))
                            else if (op%use_2bc(1) == 1) then !1bc + 2bc
                               op%mat%elem(ipt) = -dot_product(wf_1(:) * (1 + correction_2bc_axial_charge(:)), dr_wf_2(:))      &
                                   - xl2*dot_product(wf_1(:) * (1 + correction_2bc_axial_charge(:)), y(:)*wf_2(:))
                            else if (op%use_2bc(1) == 2) then !just 2bc
                               op%mat%elem(ipt) = -dot_product(wf_1(:) * correction_2bc_axial_charge, dr_wf_2(:))      &
                               - xl2*dot_product(wf_1(:) * correction_2bc_axial_charge, y(:)*wf_2(:))
                            end if
                         else if ((xl1 == xl2 + 1) .and. (xs1 == xs2 - 2)) then
                            if (op%use_2bc(1) == 0 .or. op%use_2bc(5) == 0) then !just one body
                               op%mat%elem(ipt) = -dot_product(wf_1(:), dr_wf_2(:))      &
                                   + xl2*dot_product(wf_1(:), y(:)*wf_2(:))
                            else if (op%use_2bc(1) == 1) then !1bc + 2bc
                               op%mat%elem(ipt) = -dot_product(wf_1(:) * (1 + correction_2bc_axial_charge(:)), dr_wf_2(:))      &
                                   + xl2*dot_product(wf_1(:) * (1 + correction_2bc_axial_charge(:)), y(:)*wf_2(:))
                            else if (op%use_2bc(1) == 2) then !just 2bc
                               op%mat%elem(ipt) = -dot_product(wf_1(:) * correction_2bc_axial_charge(:), dr_wf_2(:))      &
                                   + xl2*dot_product(wf_1(:) * correction_2bc_axial_charge(:), y(:)*wf_2(:))
                            end if
                         end if
 
                end select ! operator_name
 
             end do ! <1|
          end do ! |2>
       end do ! blocks
 
       if (debug/=0) then
          print *, "END GT 1Body"
       end if
 
    end subroutine ext_field_operator
 
 
    !----------------------------------------------------------------------------
    ! Assertion regarding parity. There has to be a good way to store all these
    ! properties (parity, |K_max|, etc.) of all these operators.
    !----------------------------------------------------------------------------
    subroutine assert_parity(label, pty)
       implicit none
       logical,           intent(in) :: pty
       character(len=80), intent(in) :: label
 
       select case (label)
          ! Even parity - parity_even .eqv. .TRUE.
          case ('F', 'GT')
             if (pty .eqv. .false.) then
                call error_wrong_parity(label)
             end if
          ! Odd parity - parity_even .eqv. .FALSE.
          case  ('RS0', 'RS1', 'RS2', 'R', 'P', 'PS0', 'RI', 'RS0I', 'RS1I')
             if (pty .eqv. .true.) then
                call error_wrong_parity(label)
             end if
          case default
             call error_unknown_operator(label)
       end select
    end subroutine assert_parity
 
 
    !----------------------------------------------------------------------------
    ! Assertion regarding |K| ranges.
    !----------------------------------------------------------------------------
    subroutine assert_K_in_range(K, label)
       implicit none
       integer,           intent(in) :: K
       character(len=80), intent(in) :: label
 
       select case (label)
          ! Kmax = 0
          case ('F', 'RS0', 'PS0', 'RS0I')
             if (abs(K) > 0) then
                call error_K_out_of_range(label, 0)
             end if
          ! Kmax = 1
          case  ('GT', 'R', 'P', 'RS1', 'RI', 'RS1I')
             if (abs(K) > 1) then
                call error_K_out_of_range(label, 1)
             end if
          ! Kmax = 2
          case ('RS2')
             if (abs(K) > 2) then
                call error_K_out_of_range(label, 2)
             end if
          case default
             call error_unknown_operator(label)
       end select
    end subroutine assert_K_in_range
 
    !----------------------------------------------------------------------------
    ! Assertion regarding use_2bc values
    !----------------------------------------------------------------------------
    subroutine set_use_2bc(op, use_2bc)
       use type_extfield
       use pnfam_constants, only : get_digit
       implicit none
       type(external_field), intent(inout) :: op
       integer, intent(in) :: use_2bc
       integer :: ierr, i1, i2, i3, i4, i5, i6
 
       ierr = 0
       op%use_2bc = 0
       if (use_2bc == 0) return
 
       ! Extract digits
       i1 = get_digit(use_2bc, 5) ! 1=1+2Body, 2=2Body only
       i2 = get_digit(use_2bc, 4) ! 1=Full Fam, 2=SNM+LDA, 3=ASNM+LDA,
                                  ! 4=DME(exc), 5=DME(exc)+FAM(direct),
                                  ! 6=spin-current sigma(div J)
       i3 = get_digit(use_2bc, 3) ! 1=Gamma, 2=Delta, 3=Gamma+Delta (for all operators with the full
                                  ! current, i2=1, i4=3, i5=3, i6=4,5. The approximations have only Gamma)
       i4 = get_digit(use_2bc, 2) ! if >0, then 2bc P current is active:   1=Fermi gas, 2=DME, 3=Full
       i5 = get_digit(use_2bc, 1) ! if >0, then 2bc PS0 current is active: 1=Fermi gas, 2=DME, 3=Full
       i6 = get_digit(use_2bc, 0) ! if >0, then 2bc RS0, RS1, RS2 (Spin-Dipole) currents are active:
                                  ! 1=SNM, 2=ASNM, 3=DME, 4=Full, 5=Full with the c6 term (only in RS1)
 
       op%use_2bc(1) = i1
       op%use_2bc(2) = i2
       op%use_2bc(3) = i3
       op%use_2bc(4) = i4
       op%use_2bc(5) = i5
       op%use_2bc(6) = i6
       ! Check valid digits. i2 can be equal to 0 (no GT 2bc)
       if ((i1 < 1 .or. i1 > 2) .or. (i2 < 0 .or. i2 > 6) .or. (i3 < 1 .or. i3 > 3) .or. i4 > 3 .or. i5 > 3 .or. i6 > 5) then
          ierr = 1
       ! The pairing field needs the full current for at least one operator. The approximations have only
       ! Gamma, so they can't be used for GT if only Delta is requested.
       else if (i3 /= 1 .and. i2 /= 1 .and. i4 /= 3 .and. i5 /= 3 .and. i6 < 4) then
          ierr = 2
       else if (i3 == 2 .and. i2 > 1) then
          ierr = 2
       end if
       if (ierr==1) call abort(" Error: Invalid value supplied for two_body_current_mode.")
       if (ierr==2) call abort(" Error: The pairing field of the two-body current (3rd digit = 2 or 3) needs the full current" &
          //" (2nd digit = 1, 4th or 5th digit = 3, or 6th digit = 4 or 5).")
       call check_regulator(op)
   
    end subroutine set_use_2bc
 
    !----------------------------------------------------------------------------
    ! The regulator is only implemented for the full two-body current. The approximations have only Gamma,
    ! so they can be used if only Delta is regulated.
    !----------------------------------------------------------------------------
    subroutine check_regulator(op)
       use type_extfield
       use type_extfield_2bc, only : regulated
       use pnfam_setup, only : two_body_current_regulator, two_body_current_reg_fields, two_body_current_cutoff
       implicit none
       type(external_field), intent(in) :: op
       integer :: digit
       if (two_body_current_regulator == 0) return
       if (two_body_current_regulator /= 1) call abort(" Error: Invalid value supplied for two_body_current_regulator" &
          //" (0 = none, 1 = gaussian of the momentum transfer).")
       if (two_body_current_reg_fields < 1 .or. two_body_current_reg_fields > 3) call abort( &
          " Error: Invalid value supplied for two_body_current_reg_fields (1 = Gamma, 2 = Delta, 3 = both).")
       if (.not. two_body_current_cutoff > 0) call abort(" Error: two_body_current_cutoff must be positive (MeV).")
       select case (op%label)
          case ('GT');  digit = op%use_2bc(2)
          case ('P');   digit = op%use_2bc(4)
          case ('PS0'); digit = op%use_2bc(5)
          case ('RS0','RS1','RS2','RS0I','RS1I'); digit = op%use_2bc(6)
          case default; digit = 0
       end select
       if (digit /= 0 .and. .not. has_full_2bc(op) .and. regulated(1)) call abort( &
          " Error: The regulator of the two-body mean field needs the full current for the operator "//trim(op%label)//".")
    end subroutine check_regulator

    !----------------------------------------------------------------------------
    ! Error messages for various cases
    !----------------------------------------------------------------------------
    subroutine error_unknown_operator(name)
       implicit none
       character(len=*), intent(in) :: name
       character(len=200) :: st
 
       write(st,'(3a)') 'Error: Unknown operator "', trim(name), '" in extfield.'
       call abort(st)
    end subroutine error_unknown_operator
 
    subroutine error_wrong_parity(name)
       implicit none
       character(len=*), intent(in) :: name
       character(len=200) :: st
 
       write(st,'(3a)') 'Error: Incorrect parity for operator "', trim(name), '" in extfield.'
       call abort(st)
    end subroutine error_wrong_parity
 
    subroutine error_K_out_of_range(name, K_max)
       implicit none
       integer,          intent(in) :: K_max
       character(len=*), intent(in) :: name
       character(len=200) :: st
 
       write(st,'(3a)') 'Error: K out of range for operator "', trim(name), '" in extfield.'
       call writelog(st)
       write(st,'(a, 1i1)')   'Expected |K| <= ', K_max
       call writelog(st)
       call abort
    end subroutine error_K_out_of_range
    
    
    !-----------------------------------------------------------------------------
    ! This subroutine for initializing the f matrix block structure for general K
    ! and parity;  The HFBTHO basis must be read in before calling this!
    !-----------------------------------------------------------------------------
    subroutine init_fam_mapping(op)
       use type_blockmatrix, only : allocate_blockmatrix, nb, db
       use type_extfield
       use hfb_solution, only : nl, ns, npar
       implicit none
       
       type(external_field), intent(inout) :: op
       
       ! These are assigned from the operator
       integer :: k     ! change in angular momentum projection
       logical :: pty   ! .true. = parity conserved, .false. = parity flipped
       
       integer :: i1, i2, ip1, ip2, i
       integer :: aux1(nb), aux2(nb)
       integer :: nbb                          ! the number of FAM blocks
       integer, allocatable :: ib1(:), ib2(:)  ! the THO basis blocks the FAM block connects <1|FAM|2>
       logical :: pty_blocks
       
       ! K and parity come from the operator itself
       k = op%k
       pty = op%parity_even
       
       ! Since there may be empty (missing) blocks in the THO, we have to count
       ! the number of blocks we'll have the brute way
       pty_blocks = .true.
       ip1 = 1
       do i1=1,nb
          if (any(npar(ip1:ip1+db(i1)-1) /= npar(ip1))) then
             pty_blocks = .false.
             exit
          end if
          ip1 = ip1 + db(i1)
       end do
       nbb = 0
       ip1 = 1
       do i1=1,nb
          ip2 = 1
          do i2=1,nb
             ! Use the first state in the block to determine if Omega and parity match
             if ( (2*nl(ip1)+ns(ip1)-2*nl(ip2)-ns(ip2) == 2*k) .and. &
                  (.not. pty_blocks .or. (pty_blocks .and. (npar(ip1)==npar(ip2) .eqv. pty))) ) then
                ! Found a correspondence: add it to the temporary FAM block list
                ! and exit the inner loop
                nbb = nbb + 1
                aux1(nbb) = i1
                aux2(nbb) = i2
                exit
             end if
             ip2 = ip2 + db(i2)
          end do
          ip1 = ip1 + db(i1)
       end do
       
       ! Now that we know how many FAM blocks exist, we can allocate the actual
       ! FAM block arrays and fill them with the temporary arrays
       if (nbb > 0) then
          allocate(ib1(nbb), ib2(nbb))
          ib1(:) = aux1(1:nbb) ; ib2(:) = aux2(1:nbb)
       else
          call abort(" ERROR: The K and parity are outside the model space. Aborting.")
       end if
       
       ! Initialize the block structure of the matrix f
       call allocate_blockmatrix(op%mat, sum(db(ib1(:))*db(ib2(:))))
       do i = 1, nbb
          op%mat%ir2c(ib1(i)) = ib2(i)
          op%mat%ic2r(ib2(i)) = ib1(i)
       end do
       ip1 = 1
       do i = 1, nb
          if (op%mat%ir2c(i) > 0) then
             op%mat%ir2m(i) = ip1
             op%mat%ic2m(op%mat%ir2c(i)) = ip1
             ip1 = ip1 + db(i)*db(op%mat%ir2c(i))
          end if
       end do
       
    end subroutine
    
    
    !-----------------------------------------------------------------------------
    ! Block structure of the pairing fields Delta(+) and Delta(-) of a two-body current.
    ! If f connects Omega_a = Omega_c + K, then they connect Omega_a + Omega_c = K for Delta(+)
    ! and = -K for Delta(-). These are the blocks of f with the column (row) replaced by its
    ! time-reversed partner. init_fam_mapping must be called first.
    !-----------------------------------------------------------------------------
    subroutine init_pairing_mapping(op)
       use type_blockmatrix, only : allocate_blockmatrix, nb
       use type_extfield
       implicit none
       type(external_field), intent(inout) :: op
       integer :: ir, ic

       call allocate_blockmatrix(op%mat12, size(op%mat%elem))
       call allocate_blockmatrix(op%mat21, size(op%mat%elem))
       op%mat12%elem = 0; op%mat12%ir2c = 0
       op%mat21%elem = 0; op%mat21%ir2c = 0
       do ir = 1, nb
          ic = op%mat%ir2c(ir)
          if (ic == 0) cycle
          op%mat12%ir2c(ir) = partner(ic)
          op%mat21%ir2c(partner(ir)) = ic
       end do
       call set_storage(op%mat12)
       call set_storage(op%mat21)

    contains

       ! The first half of the blocks has Omega > 0, the second half their time-reversed partners
       integer function partner(ib)
          integer, intent(in) :: ib
          partner = merge(ib+nb/2, ib-nb/2, ib <= nb/2)
       end function partner

       ! Fill the other index arrays from ir2c, storing the blocks in the order of the rows
       subroutine set_storage(mat)
          use type_blockmatrix, only : blockmatrix, db
          type(blockmatrix), intent(inout) :: mat
          integer :: i, j, im
          mat%ic2r = 0; mat%ir2m = 0; mat%ic2m = 0
          im = 1
          do i = 1, nb
             j = mat%ir2c(i)
             if (j == 0) cycle
             mat%ic2r(j) = i
             mat%ir2m(i) = im
             mat%ic2m(j) = im
             im = im + db(i)*db(j)
          end do
       end subroutine set_storage

    end subroutine init_pairing_mapping


    subroutine deallocate_extfield(e)
       use type_extfield
       use type_blockmatrix, only : deallocate_blockmatrix
       implicit none
       type(external_field), intent(inout) :: e
       
       call deallocate_blockmatrix(e%mat)
       if (allocated(e%mat12%elem)) call deallocate_blockmatrix(e%mat12)
       if (allocated(e%mat21%elem)) call deallocate_blockmatrix(e%mat21)
       
    end subroutine deallocate_extfield
    
    
    !----------------------------------------------------------------------------
    ! Return the number of possible cross-terms for a given K and parity.
    !----------------------------------------------------------------------------
    function number_crossterms(op)
       use type_extfield
       implicit none
       type(external_field), intent(in) :: op
       integer :: number_crossterms
       
       number_crossterms = 0
       if (op%parity_even .eqv. .false.) then
          select case (trim(op%label))
             case ('R', 'P', 'RS1', 'RI', 'RS1I')
                number_crossterms = 5 !With addition of RI, RS1I
             case ('RS0', 'PS0', 'RS0I')
                number_crossterms = 3 !With addition of RS0I
             case default
                number_crossterms = 0
          end select
       end if
    end function number_crossterms
    
    
    !----------------------------------------------------------------------------
    ! Define the various cross-terms and labels depending on the intrinsic
    ! J-value of the operator
    ! 11/29/23: Add two body current mode handling for the P operator.
    !----------------------------------------------------------------------------
    subroutine setup_crossterms(op, crossterms, n, use_2bc)
       use type_extfield
       implicit none
       type(external_field), intent(in) :: op
       type(external_field), dimension(:), allocatable, intent(inout) :: crossterms
       integer, intent(out) :: n
       integer, optional, intent(in) :: use_2bc
       
       integer :: nxterms, ixterm, ibeta
       
       ! Count the cross-terms and allocate space
       nxterms = number_crossterms(op=op)
       n = nxterms
       
       ! No cross-terms means no work
       if (nxterms == 0) then
          return
       ! Otherwise, allocate the space and set them up
       else
          call deallocate_crossterms(crossterms)
          allocate(crossterms(1:nxterms))
          
          ! Is the operator beta+ or beta-?
          ! 0 if beta+, 1 if beta- to be the argument for the parameter array cbeta
          ibeta = merge(1, 0, op%beta_minus)
          
          ! Ordering is *VERY* important. If any changes are made here, they
          ! should be compared with the expected cross-term orderings in the
          ! computation of forbidden decay rates!
          ! J = 0
          if (nxterms == 3) then
             ! OP x RS0
             ixterm = 1
             call init_external_field(cbeta(ibeta), label='RS0', k=op%k, op=crossterms(ixterm), use_2bc = use_2bc)
             crossterms(ixterm)%label = trim(op%label)//'x'//trim(crossterms(ixterm)%label)
             ! OP x PS0
             ixterm = 2
             call init_external_field(cbeta(ibeta), label='PS0', k=op%k, op=crossterms(ixterm), use_2bc = use_2bc)
             crossterms(ixterm)%label = trim(op%label)//'x'//trim(crossterms(ixterm)%label)
             ! OP x RS0I
             ixterm = 3
             call init_external_field(cbeta(ibeta), label='RS0I', k=op%k, op=crossterms(ixterm), use_2bc = use_2bc)
             crossterms(ixterm)%label = trim(op%label)//'x'//trim(crossterms(ixterm)%label)
          ! J = 1
          else if (nxterms == 5) then
             ! OP x R
             ixterm = 1
             call init_external_field(cbeta(ibeta), label='R', k=op%k, op=crossterms(ixterm))
             crossterms(ixterm)%label = trim(op%label)//'x'//trim(crossterms(ixterm)%label)
             ! OP x RS1
             ixterm = 2
             call init_external_field(cbeta(ibeta), label='RS1', k=op%k, op=crossterms(ixterm), use_2bc = use_2bc)
             crossterms(ixterm)%label = trim(op%label)//'x'//trim(crossterms(ixterm)%label)
             ! OP x P
             ixterm = 3
             call init_external_field(cbeta(ibeta), label='P', k=op%k, op=crossterms(ixterm), use_2bc = use_2bc)
             crossterms(ixterm)%label = trim(op%label)//'x'//trim(crossterms(ixterm)%label)
             ! OP x RI
             ixterm = 4
             call init_external_field(cbeta(ibeta), label='RI', k=op%k, op=crossterms(ixterm), use_2bc = use_2bc)
             crossterms(ixterm)%label = trim(op%label)//'x'//trim(crossterms(ixterm)%label)
             ! OP x RS1I
             ixterm = 5
             call init_external_field(cbeta(ibeta), label='RS1I', k=op%k, op=crossterms(ixterm), use_2bc = use_2bc)
             crossterms(ixterm)%label = trim(op%label)//'x'//trim(crossterms(ixterm)%label)
          end if
       end if
    end subroutine setup_crossterms
    
    
    subroutine deallocate_crossterms(crossterms)
       use type_extfield
       implicit none
       type(external_field), dimension(:), allocatable, intent(inout) :: crossterms
       
       integer :: i
       
       if (allocated(crossterms)) then
          do i=1,size(crossterms)
             call deallocate_extfield(crossterms(i))
          end do
          deallocate(crossterms)
       end if
       
    end subroutine deallocate_crossterms
 
    !----------------------------------------------------------------------------
    ! TBC NUCLEAR MATTER APPROXIMATION + LDA: PRD 88, 083516 (2013), Eq. 16, A11, A12
    ! Note: Eq. 16 has a typo, there is no 1/4m in the c3 term.
    ! Note: Eq. A11/A12 I cannot reproduce the correct result, there might be a typo
    ! Note: Dimensions are rho = 1/fm^3 , kf = 1/fm
    !----------------------------------------------------------------------------
 
    ! P=p=0 limit, I2=I1==I0 (Klos 2013 Eq.14, Verified by Evan 4/23/21)
    function tbc_nmlda_I0(kf) result(I0)
       use pnfam_constants, only : pi, Mpi, hbarc
       use hfb_solution, only : nghl
       implicit none
       real(dp), intent(in) :: kf
       real(dp) :: kf3, kf2, I0
       real(dp) :: m
 
       m = Mpi/hbarc
       kf2 = kf*kf
       kf3 = kf*kf*kf
 
       I0 = 1.0_dp - 3.0_dp*m*m/(kf2) + 3.0_dp*m*m*m/(kf3)*atan(kf/m)
 
    end function
 
    function tbc_nmlda_I1(kf, Q) result(I1)
       use pnfam_constants, only : pi, Mpi, hbarc
       use hfb_solution, only : nghl
       implicit none
       real(dp), intent(in) :: kf, Q
 
       real(dp) :: kf3, kf2
       real(dp) :: aux1, aux2, aux3, aux4, aux5, I1
       real(dp) :: m
 
       m = Mpi/hbarc
       kf2 = kf*kf
       kf3 = kf*kf*kf
 
       aux1 = 1.0_dp/(512.0_dp*kf3*Q**3)
       aux2 = 8*kf*Q*(48*(kf2 + m*m)**2 + 32*(kf2 - 3*m*m)*Q*Q - 3*Q**4)
       aux3 = 768*m**3*Q**3*(atan((2*kf+Q)/(2*m)) + atan((2*kf-Q)/(2*m))) !atan(2*m*kf/(m*m + 0.25_dp*Q*Q - kf2))
       aux4 = 3*(16*(kf2 + m*m)**2 - 8*(kf2 - 5*m*m)*Q*Q + Q**4)*(4*(kf2 + m*m) - Q*Q)
       aux5 = log((m*m + (kf - Q*0.5_dp)**2)/(m*m + (kf + Q*0.5_dp)**2))
       I1 = aux1*(aux2 + aux3 + aux4*aux5)
 
    end function
 
    function tbc_nmlda_I2(kf, Q) result(I2)
       use pnfam_constants, only : pi, Mpi, hbarc
       use hfb_solution, only : nghl
       implicit none
 
       real(dp), intent(in) :: kf, Q 
 
       real(dp) :: kf3, kf2
       real(dp) :: aux1, aux2, aux3, aux4, aux5, I2
       real(dp) :: m
 
       m = Mpi/hbarc
       kf2 = kf*kf
       kf3 = kf*kf*kf
 
       aux1 = 1.0_dp/(16.0_dp*kf3*Q)
       aux2 = 8*kf*(2*kf2 - 3*m*m)*Q
       aux3 = 24*m**3*Q*(atan((2*kf+Q)/(2*m)) + atan((2*kf-Q)/(2*m))) !atan((2*m*kf)/(m*m + 0.25_dp*Q*Q - kf2))
       aux4 = 3*m*m*(4*kf2 - Q*Q + 4*m*m)
       aux5 = log((m*m + (kf - Q*0.5_dp)**2)/(m*m + (kf + Q*0.5_dp)**2))
       I2 = aux1*(aux2 + aux3 + aux4*aux5)
 
    end function
 
    ! Fermi momentum from density for SNM (rho_snm = rhop+rhon)
    function lda_kf_snm(rho) result(kf)
       use pnfam_constants, only : pi
       use hfb_solution, only : nghl
       implicit none
       real(dp), dimension(nghl), intent(in) :: rho
       real(dp), dimension(nghl) :: kf
 
       kf = 0
       kf = (1.5_dp*pi*pi*rho)**(1.0_dp/3.0_dp)
 
    end function
 
    ! Fermi momentum from density for ASNM (twice that of SNM, rho = rhop or rhon)
    function lda_kf_asnm(rho) result(kf)
       use pnfam_constants, only : pi
       use hfb_solution, only : nghl
       implicit none
       real(dp), dimension(nghl), intent(in) :: rho
       real(dp), dimension(nghl) :: kf
 
       ! Kf is twice Kf of SNM
       kf = 0
       kf = (3.0_dp*pi*pi*rho)**(1.0_dp/3.0_dp)
 
    end function
 
    ! Density dependent coeff of (sigma tau) from effective 2BC
    function tbc_nmlda_da1(rhon, rhop, Q_per_kf, snm) result(da1)
       use pnfam_constants, only : pi, Mpi, hbarc, Fpi, Mn, gA
       use hfb_solution, only : nghl
       use type_extfield_2bc, only : c3, c4, use_p
       implicit none
 
       real(dp), dimension(nghl), intent(in) :: rhon, rhop
       real(dp), intent(in) :: Q_per_kf
       logical, intent(in) :: snm
 
       real(dp) :: caux0, caux3, caux4, ki, ri, Qi, I1, I2
       real(dp), dimension(nghl) :: da1, rho, kf, Q
       integer :: it, i
 
       da1 = 0; rho = 0; kf = 0; Q = 0
 
       ! Factor out gA (note no factor of 1/2 as in TBC module)
       caux0 = (hbarc*hbarc*hbarc)/(Mn*Fpi*Fpi)
       caux3 = -1.0_dp/3.0_dp*c3
       if (use_p) then
          caux3 = caux3 + 1.0_dp/12.0_dp
       end if
       caux4 =  1.0_dp/3.0_dp*(c4 + 0.25_dp)
 
       do it=1,3
          ! Handle loop
          if (snm) then
              if (it/=3) cycle
          else
              if (it==3) cycle
          end if
 
          ! Get isospin specific quantities
          if (it==1) then
             rho = rhon
             kf  = lda_kf_asnm(rho)
          else if (it==2) then
             rho = rhop
             kf  = lda_kf_asnm(rho)
          else
             rho = rhop + rhon
             kf  = lda_kf_snm(rho)
          end if
 
          ! Compute contributions
          do i=1,nghl
             ki = kf(i)
             ri = rho(i)
             Qi = ki*Q_per_kf
             if (abs(Qi) < 1e-3) then
                I1 = tbc_nmlda_I0(ki)
                I2 = I1
             else
                ! I haven't derived this yet.
                !  1. There might be "cross terms", like (I1(kn, Qn) + I1(kn, Qp))*0.5_dp and vice versa
                !  2. I might need the pseudo scalar terms. p=0, but P=Q/=0...
                I1 = tbc_nmlda_I1(ki,Qi) 
                I2 = tbc_nmlda_I2(ki,Qi)
             end if
             da1(i) = da1(i) + caux0*ri*(caux4*(3.0_dp*I2 - I1) + caux3*I1)
          end do
       end do
 
    end function
 
    !tbc_nmlda_I0 function from above, but takes in/returns a full vector of size nghl.
    function tbc_nmlda_I0_vec(kf) result(I0)
       use pnfam_constants, only : pi, Mpi, hbarc
       use hfb_solution, only : nghl
       implicit none
       real(dp), dimension(nghl), intent(in) :: kf
       real(dp), dimension(nghl) :: kf3, kf2, I0
       real(dp) :: m
 
       m = Mpi/hbarc
       kf2 = kf*kf
       kf3 = kf*kf*kf
 
       I0 = 1.0_dp - 3.0_dp*m*m/(kf2) + 3.0_dp*m*m*m/(kf3)*atan(kf/m)
    end function
 
    !3/5/24: 2 body correction term for the rsL operators (expansion of e^-iqr term with two-body Gamow-Teller term).
    !See arXiv:1403.7860v1 "Chiral Two-Body Currents and Neutrinoless Double-Beta Decay" eq 7, "Large-scale nuclear structure calculations for spin-dependent WIMP scattering" eq 14
    !The expression matches with the symmetric nuclear matter effective 2bc for the Gamow-Teller operator.
    !(Contact term in rho_fac is rho * cd / (Mn * Fpi^2); exchange term in tbc_nmlda_i1 is rho/(Mn * Fpi^2) * (I_0(rho)*(2/3 c4 - 1/3 c3 + 1/6))

    !2/6/26: test using the DME exc for this instead. Accept use_2bc(2) as a second parameter; if 4 or 5, then use DME instead of SNM/ASNM LDA. 
    function forbidden_2bc_rsL(use_2bc_6) result (iout)
       use hfb_solution, only : nghl
       use hfb_solution, only : hfb_density_coord
       use type_extfield_2bc, only : caux,c3,c4, cd, regulated
       use pnfam_constants, only : Mpi, hbarc, IT_ISOSCALAR, IT_PROTON, IT_NEUTRON
       implicit none
       integer, intent(in) :: use_2bc_6 
       logical :: snm
       real(dp), dimension(nghl) :: rho, kf, i0, iout, rhon, rhop
       real(dp) :: m, ca, ch
       character(200) :: st
       if(use_2bc_6 == 1) then
         snm = .true.
       else
         snm = .false.
       endif
       
       ! Constants
       m = Mpi/hbarc
       ca = 2*caux
       ch = 1._dp/3._dp*(2*c4 - c3 + 0.5_dp)
 
       !Use the dme_exc if use_2bc(6) = 3, and add the contact term: rho_fac = (caux*2.0_dp*cd)*(rhon + rhop), since dme_exc does not include it.
       if (use_2bc_6 >= 4) then
         ! Full two-body current: only the contact term (with a regulator, it is calculated with the rest)
         call hfb_density_coord(IT_ISOSCALAR, rho)
         iout = ca*rho*cd
         if (regulated(1)) iout = 0
       else if (use_2bc_6 == 3) then
         call hfb_density_coord(IT_ISOSCALAR, rho)
         i0 = dme_exc()
         iout = ca*rho*cd + i0
       else
         ! Densities
         if (snm) then
            call hfb_density_coord(IT_ISOSCALAR, rho)
            kf = lda_kf_snm(rho)
            i0 = tbc_nmlda_I0_vec(kf)
            iout = ca*rho*(cd+ch*i0)
         else
            call hfb_density_coord(IT_NEUTRON,rhon)
            call hfb_density_coord(IT_PROTON, rhop)
            iout = ca*(rhon + rhop)*cd + ca*ch*rhon*tbc_nmlda_I0_vec(lda_kf_asnm(rhon)) + ca*ch*rhop*tbc_nmlda_I0_vec(lda_kf_asnm(rhop))
         endif
      endif
       !call hfb_density_coord(IT_ISOSCALAR, rho)
       !kf = lda_kf_snm(rho)
       !i0 = tbc_nmlda_I0_vec(kf)
       !iout = ca*rho*(cd+ch*i0)
 
       !testing
       !write(st,'(a20,f10.5,a20,f10.5,a20)') 'iout value for kf ', kf(10), 'iout', iout(10), 'in gt2bc.'
       !call writelog(st)
    end function
 
    function dme_u00(kf) result(u00)
       use hfb_solution, only : nghl
       use pnfam_constants, only : hbarc, Mpi
       implicit none
       real(dp), dimension(nghl), intent(in) :: kf
       real(dp), dimension(nghl) :: u00
       real(dp) :: m, limitAtZero
       integer :: loopvar
 
       m = Mpi/hbarc
       u00 = 1.5_dp/(kf*kf)*(1 - m/kf*atan(2*kf/m) + m*m/(4.0_dp*kf*kf)*log(1 + 4*kf*kf/(m*m)))
 
       limitAtZero = 1.0_dp / (m*m) !this function converges to 1/M^2 at zero, but oscillates due to roundoff error around kf = 0.2 MeV.
       do loopvar=1,nghl  
          if (kf(loopvar) < 0.001) then
             u00(loopvar) = limitAtZero
          endif
       end do  
    end function
 
    function dme_u02(kf) result(u02)
       use hfb_solution, only : nghl
       use pnfam_constants, only : hbarc, Mpi
       implicit none
       real(dp), dimension(nghl), intent(in) :: kf
       real(dp), dimension(nghl) :: u02
       real(dp) :: m
       integer :: loopvar
 
       m = Mpi/hbarc
       u02 = 0.75_dp/(kf*kf)*(log(1.0_dp + 4.0_dp*kf*kf/(m*m)) - 4.0_dp*kf*kf/(4.0_dp*kf*kf+m*m))
       do loopvar=1,nghl  
          if (kf(loopvar) < 0.00005) then !0.01 MeV -> 5e-5 fm^-1 is a reasonable cutoff.
             u02(loopvar) = 0
          endif
       end do  
    end function
 
    !need a separate function to handle U_0^2/k_F^2. 
    function dme_u02_kf2(kf) result(u02)
       use hfb_solution, only : nghl
       use pnfam_constants, only : hbarc, Mpi
       implicit none
       real(dp), dimension(nghl), intent(in) :: kf
       real(dp), dimension(nghl) :: u02
       real(dp) :: m, limitAtZero
       integer :: loopvar
 
       m = Mpi/hbarc
       u02 = 0.75_dp/(kf*kf*kf*kf)*(log(1.0_dp + 4.0_dp*kf*kf/(m*m)) - 4.0_dp*kf*kf/(4.0_dp*kf*kf+m*m))
       limitAtZero = 6.0_dp / (m**4)
 
       do loopvar=1,nghl  
          if (kf(loopvar) < 0.001) then !reasonable cutoff, see plot.
             u02(loopvar) = limitAtZero
          endif
       end do  
    end function
 
    !U_2^2 function used in vector current. Since it's divided by kF^2 and multiplied by rho, include all the prefactors.
    function dme_u22(kf) result(u22)
       use hfb_solution, only : nghl
       use pnfam_constants, only : hbarc, Mpi, pi
       implicit none
       real(dp), dimension(nghl), intent(in) :: kf
       real(dp), dimension(nghl) :: u22
       real(dp) :: m
 
       m = Mpi/hbarc
       !fixed definition from Dr Engel's DME currents paper. No oscillation
       u22 = -1.0_dp * kf / (3.0_dp*pi*pi) * (1.0_dp + 8.0_dp*kf*kf/(4.0_dp*kf*kf+m*m) - m*m/(4.0_dp*kf*kf)*log(1.0_dp + 4.0_dp*kf*kf/(m*m)))
       !u22 = 3.0_dp*kf*kf/(8.0_dp*m*m*(4.0_dp*kf*kf+m*m))*(48.0_dp + 20.0_dp*m*m/(kf*kf) &
       !      + m*(4.0_dp*kf*kf + m*m)/(kf*kf*kf)*(m/kf*log(m*m/(4.0_dp*kf*kf + m*m)) - 8.0_dp*atan(2*kf/m)))
 
    end function
 
    function dme_exc() result(rf)
       use hfb_solution, only : nghl
       use hfb_solution, only : hfb_density_coord, d2rho, tau
       use type_extfield_2bc, only : caux, d1,d2,c3,c4
       use pnfam_constants, only : Mpi, hbarc, IT_ISOSCALAR, IT_PROTON, IT_NEUTRON
       implicit none
       real(dp), dimension(nghl) :: rho, kf, u02, u00, u02_kf2, rf1, rf2, rf, d2r0, tau0
       real(dp) :: m, ca, ch, cc
 
       ! Constants
       m = Mpi/hbarc
       ca = 2*caux
       ch = 1._dp/3._dp*(2*c4 - c3 + 0.5_dp)
       cc = -d1 + 2*d2
 
       ! Densities
       call hfb_density_coord(IT_ISOSCALAR, rho)
       d2r0 = d2rho(:,IT_NEUTRON)+d2rho(:,IT_PROTON)
       tau0 = tau(:,IT_NEUTRON)+tau(:,IT_PROTON)
 
       ! DME integrals
       kf = lda_kf_snm(rho) ! 1/fm
       u00 = dme_u00(kf) ! fm^2
       u02 = dme_u02(kf) ! fm^2
       u02_kf2 = dme_u02_kf2(kf)
 
       ! Full expression
       rf1 = ca*(ch*(1 - m*m*u00 - m*m*u02*0.1_dp) + cc)*rho
       rf2 = ca*ch*m*m/(6)*u02_kf2*(0.25_dp*d2r0 - tau0)
       !rf2 = ca*ch*m*m/(6*kf*kf)*u02*(0.25_dp*d2r0 - tau0)
       rf = rf1 - rf2

    end function

    !---------------------------------------------------------------------------
    ! I2 radial integral of the O(q) spin-current DME current (Eq. 19):
    !   I2(kF) = 4(8kF^2 + 3m^2)/(m^2 (4kF^2 + m^2)^2)
    !          + 3/(4 kF^2 m^2) ln(1 + 4kF^2/m^2)          [fm^4]
    ! The rational part is smooth in kF^2 and safe at any kF; only the log part
    ! needs the small-kF series (see kf_small above).
    !---------------------------------------------------------------------------
    function dme_i2(kf) result(i2)
       use hfb_solution, only : nghl
       use pnfam_constants, only : hbarc, Mpi
       implicit none
       real(dp), dimension(nghl), intent(in) :: kf
       real(dp), dimension(nghl) :: i2, rat, safe
       real(dp) :: m

       m   = Mpi/hbarc
       rat = 4.0_dp*(8.0_dp*kf*kf + 3.0_dp*m*m)/(m*m*(4.0_dp*kf*kf + m*m)**2)
       safe = max(kf, kf_small)   ! keep the log branch away from tiny kF
       where (kf < kf_small)
          i2 = rat + (3.0_dp/m**4 - 6.0_dp*kf*kf/m**6 + 16.0_dp*kf**4/m**8)
       elsewhere
          i2 = rat + 3.0_dp/(4.0_dp*safe*safe*m*m) &
                     *log(1.0_dp + 4.0_dp*safe*safe/(m*m))
       end where

    end function

    !---------------------------------------------------------------------------
    ! K1 radial integral of the O(q) spin-current DME current (Eq. 20). The Oq
    ! term carries only one power of r (from the spin density, no sin) and the
    ! weight Y1, so it needs its own integral:
    !   K1(kF) = 4pi Int dr r^2 [j0(kF r)]^2 Y1(r)
    !          = 1/(4kF^2) ln(1 + 4kF^2/m^2) + 2/(m^2 + 4kF^2)     [fm^2]
    ! Same small-kF treatment as I2: only the log term is expanded.
    !---------------------------------------------------------------------------
    function dme_k1(kf) result(k1)
       use hfb_solution, only : nghl
       use pnfam_constants, only : hbarc, Mpi
       implicit none
       real(dp), dimension(nghl), intent(in) :: kf
       real(dp), dimension(nghl) :: k1, rat, safe
       real(dp) :: m

       m   = Mpi/hbarc
       rat = 2.0_dp/(m*m + 4.0_dp*kf*kf)
       safe = max(kf, kf_small)
       where (kf < kf_small)
          k1 = rat + (1.0_dp/(m*m) - 2.0_dp*kf*kf/m**4 &
                      + 16.0_dp/3.0_dp*kf**4/m**6)
       elsewhere
          k1 = rat + 1.0_dp/(4.0_dp*safe*safe) &
                     *log(1.0_dp + 4.0_dp*safe*safe/(m*m))
       end where

    end function

    !---------------------------------------------------------------------------
    ! Spin-current sigma(q.J^S) piece of the O(q) DME exchange current, written
    ! as a multiplicative correction to the one-body Gamow-Teller operator.
    !
    ! The new piece of the effective one-body current is
    !   J^e_J = gA/(mN fpi^2) { G1 (q x J^V)
    !                          - i[ G2 q(s.J^S) + G3 J^S(s.q) + G4 s(q.J^S) ] } tau_-
    ! Of these four structures only the G4 one reduces to a multiple of the bare
    ! GT operator sigma*tau_-. Because q is the momentum transfer, the gradients
    ! can be moved onto the operator by parts, giving
    !   sigma(J^S.q) -> -i[ (J^S.grad)sigma + sigma(div J^S) ] = -i sigma(div J^S)
    ! since the Pauli matrix carries no spatial dependence, so (J^S.grad)sigma=0.
    ! The two factors of -i then combine,
    !   -i G4 sigma(q.J^S) -> (-i)(-i) G4 sigma(div J^S) = -G4 (div J^S) sigma ,
    ! i.e. a purely local, multiplicative renormalization of the GT operator that
    ! can be applied exactly like dme_exc:
    !
    !   rf = -ca * G4(kF(r)) * divJ^S(r)
    !
    ! with ca = 2*caux = hbarc^3/(Mn Fpi^2) the current prefactor with gA
    ! factored out (as in dme_exc, since the 1-body GT operator carries the gA),
    !   G4 = -m^2 (c3hat + gamma4)/60 * I2 + (1 + c6)/12 * K1     [fm^2]
    ! evaluated at the local kF(r), gamma4 = c4hat + 1/4, and
    ! div J^S = div(Jn + Jp) the isoscalar ground-state spin-orbit density
    ! [fm^-5], so rf comes out dimensionless.
    !
    ! NB: the overall sign assumes HFBTHO's dj has the same sign convention as
    ! div J^S in the notes. That is consistent with how dj enters HFBTHO's own
    ! spin-orbit energy (C^{rho div J} rho div J with C^{rho div J} = Crdj), but
    ! it is worth confirming against an independent estimate before drawing
    ! quantitative conclusions from the sign of the resulting correction.
    !---------------------------------------------------------------------------
    function dme_spin_current_gt() result(rf)
       use hfb_solution, only : nghl, hfb_density_coord, hfb_divJ_coord
       use type_extfield_2bc, only : caux, c3, c4
       use pnfam_constants, only : Mpi, hbarc, IT_ISOSCALAR
       implicit none
       real(dp), dimension(nghl) :: rho, kf, divj0, g4, rf
       real(dp) :: m, ca, gamma4

       ! c6 LEC of the O(q) current. It is not part of two_body_current_lecs
       ! (which holds c3, c4 and cD), so it is set here; ~5.83 from the chiral
       ! analysis of the axial current.
       real(dp), parameter :: c6 = 5.83_dp

       ! Constants
       m      = Mpi/hbarc
       ca     = 2.0_dp*caux        ! gA/(Mn Fpi^2), gA factored out [fm^3]
       gamma4 = c4 + 0.25_dp

       ! Densities: isoscalar rho -> local kF, and the isoscalar div J
       call hfb_density_coord(IT_ISOSCALAR, rho)
       call hfb_divJ_coord(IT_ISOSCALAR, divj0)
       kf = lda_kf_snm(rho) ! 1/fm

       ! G4 coefficient [fm^2] at the local kF
       g4 = -m*m*(c3 + gamma4)/60.0_dp * dme_i2(kf) &
            + (1.0_dp + c6)/12.0_dp * dme_k1(kf)

       ! Multiplicative GT correction (dimensionless)
       rf = -ca * g4 * divj0

    end function


    !no reason to have this in a separate function.
    function forbidden_2bc_P_old(kf, P) result(iout) !compute the integral functions of k_F, P, and Mpi.
       use hfb_solution, only : nghl
       use pnfam_constants, only : hbarc, Mpi
       implicit none
       real(dp), dimension(nghl), intent(in) :: kf
       real(dp), intent(in) :: P
       real(dp), dimension(nghl) :: iout
       real(dp) :: m
 
       m = Mpi/hbarc
       !multiply i0 by 0.5, i2 by 2.
       iout = 0.5_dp / P**3 * (-P * kf * (kf*kf + m*m + P*P) &
       + 0.25_dp * (((m*m + P*P)**2 + kf*kf * (kf*kf - 2 * P*P + 2*m*m)) * log((m*m + (P + kf)**2)/(m*m + (P - kf)**2)))) &
       + 1.0_dp / (8.0_dp * P**3) * ((-kf*kf*(kf*kf + 4.0_dp*m*m - 2.0_dp*P*P) &
       - (3.0_dp*m**4 + 4.0_dp*m*m*P*P + P**4)) * log((m*m + (P + kf)**2)/(m*m + (P - kf)**2)) + 4.0_dp*kf*P*(kf*kf+3.0_dp*m*m+P*P) )
    end function
 
    function forbidden_2bc_P() result (rf)
       use hfb_solution, only : nghl, hfb_density_coord
       use pnfam_constants, only : Mpi, Fpi, Mn, hbarc, gA, pi, IT_ISOSCALAR
       implicit none
       real(dp), dimension(nghl) :: rho, kf, rf, iout
       real(dp) :: P, m
       !character(len=200) :: st
         ! Constants
       !P = 50.0_dp / hbarc !determine an acceptable value for P. 50 MeV? convert to fm^-1. 
       P = sqrt(1.2)*1.30465 / 2.0 
       !P = 0.5477_dp * MAXVAL(kf)
       m = Mpi/hbarc
         ! DME integrals
       call hfb_density_coord(IT_ISOSCALAR, rho)
       kf = lda_kf_snm(rho) ! 1/fm
       
       !iout = 0.5_dp / P**3 * (-P * kf * (kf*kf + m*m + P*P) &
       !+ 0.25_dp * (((m*m + P*P)**2 + kf*kf * (kf*kf - 2 * P*P + 2*m*m)) * log((m*m + (P + kf)**2)/(m*m + (P - kf)**2)))) &
       !+ 1.0_dp / (8.0_dp * P**3) * ((-kf*kf*(kf*kf + 4.0_dp*m*m - 2.0_dp*P*P) &
       !- (3.0_dp*m**4 + 4.0_dp*m*m*P*P + P**4)) * log((m*m + (P + kf)**2)/(m*m + (P - kf)**2)) + 4.0_dp*kf*P*(kf*kf+3.0_dp*m*m+P*P) )
 
       !simplified version - see Backup docs for combining 2I_2 + 1/2 I.
       iout = 1.0_dp / (P**3) * (P*M*M*kf - 0.25_dp*M*M*(M*M+P*P+kf*kf)*log((m*m + (P + kf)**2)/(m*m + (P - kf)**2)))
       !iout = forbidden_2bc_P(kf, P) 
       !Full correction is gA^2 / (4pi^2 Fpi^2).
       !12/29/26: minus sign added. iout < 0 and the vector current enhances the one-body operator, like the DME and the
       !full two-body current (it is the exact exchange term in symmetric nuclear matter for a nucleon with momentum P).
       rf = -gA*gA*hbarc*Mn/ (4*pi*pi*Fpi*Fpi) * iout
       !Multiply out 1/correction factor: -Mn / hbarc.Since we would multiply by two factors of hbarc for the Fpi^2 in denominator, 
       !we end up with Mn * hbarc in numerator. don't need to worry about factoring out a gA since the original P operator has no gA.
       !write(st,'(a13,f16.3,a13, f16.3,a21)') 'max of rf  : ', MAXVAL(rf), 'min of rf  : ', MINVAL(rf), 'in forbidden 2bc exc.'
       !call writelog(st)
    end function
 
    function forbidden_2bc_PS0() result (rf)
       use hfb_solution, only : nghl, hfb_density_coord
       use pnfam_constants, only : Mpi, Fpi, Mn, hbarc, gA, pi, IT_ISOSCALAR
       implicit none
       real(dp), dimension(nghl) :: rho, kf, rf, iout
       real(dp) :: P, m
         ! Constants
       !divide by zero error when using smaller P values..
       P = sqrt(1.2)*1.30465 / 2.0 
       !P = sqrt(1.2)*1.361 / 2.0 !determine an acceptable value for P. Try using the Fermi gas mean value? (P = sqrt(6/5) * kF^2 / 2)
       !P = 0.5477_dp * MAXVAL(kf)
       m = Mpi / hbarc
         ! DME integrals
       call hfb_density_coord(IT_ISOSCALAR, rho)
       kf = lda_kf_snm(rho) ! 1/fm
 
       iout = 1.0_dp / P**3 * (-P * kf * (kf*kf + m*m + P*P) &
       + 0.25_dp * (((m*m + P*P)**2 + kf*kf * (kf*kf - 2*P*P + 2*m*m)) * log((m*m + (P + kf)**2)/(m*m + (P - kf)**2))))
       rf = -hbarc*Mn/ (8*pi*pi*Fpi*Fpi) * iout
       !factor out the gA since the PS0 ope      !inquire(file="rf_ps0.txt", exist=exists)
       !Reference the dme exc above where gA is factored out of the caux factor.
       !Prefactor here is also -1/Mn, so need to multiply by -Mn. See notes on the signs of the gA, but since this term enhances the one body piece,
       !we can determine the sign accordingly (since iout < 0)
    end function
 
    !U_11 functions in dme current.
    function dme_u11(kf) result(u11)
       use hfb_solution, only : nghl
       use pnfam_constants, only : hbarc, Mpi
       implicit none
       real(dp), dimension(nghl), intent(in) :: kf
       real(dp), dimension(nghl) :: u11
       real(dp) :: m
 
       m = Mpi/hbarc
       u11 = 1.5_dp / (kf * kf) * (atan(2.0_dp*kf/m) - 2.0_dp*kf*m/(4.0_dp*kf*kf + m*m))
    end function

    !separate function for U_11/kF^2
    function dme_u11_kf2(kf) result(u11)
       use hfb_solution, only : nghl
       use pnfam_constants, only : hbarc, Mpi
       implicit none
       real(dp), dimension(nghl), intent(in) :: kf
       real(dp), dimension(nghl) :: u11
       real(dp) :: m
       integer :: loopvar
 
       m = Mpi/hbarc
       u11 = 1.5_dp / (kf*kf*kf*kf) * (atan(2.0_dp*kf/m) - 2.0_dp*kf*m/(4.0_dp*kf*kf + m*m))
       do loopvar=1,nghl  
          if (kf(loopvar) < 0.001) then !reasonable cutoff.
             u11(loopvar) = 8.0_dp/(m*m*m*kf(loopvar)) !approximation near zero.
          endif
       end do  
 
    end function
 
    !U_1^0 function. 
    function dme_u10(kf) result(u10)
       use hfb_solution, only : nghl
       use pnfam_constants, only : hbarc, Mpi
       implicit none
       real(dp), dimension(nghl), intent(in) :: kf
       real(dp), dimension(nghl) :: u10
       real(dp) :: m, limitAtZero
       integer :: loopvar
 
       m = Mpi/hbarc
       u10 = 1.5_dp / (kf * kf) * (1.0_dp - m*m/(4.0_dp*kf*kf)*log(1.0_dp+4.0_dp*kf*kf/(m*m)))
       limitAtZero = 3.0_dp / (m*m)
       do loopvar=1,nghl  
          if (kf(loopvar) < 0.001) then !reasonable cutoff.
             u10(loopvar) = limitAtZero !approximation near zero.
          endif
       end do  
    end function
 
    !U_1,-1 function. Since this results in a singularity near 0, it includes an additional factor of kf^3 from multiplying by rho in the axial charge DME>
    function dme_u1_1(kf) result(u1_1)
       use hfb_solution, only : nghl
       use pnfam_constants, only : hbarc, Mpi
       implicit none
       real(dp), dimension(nghl), intent(in) :: kf
       real(dp), dimension(nghl) :: u1_1
       real(dp) :: m
       integer :: loopvar
 
       m = Mpi/hbarc
       u1_1 = m / (2.0_dp) * (1.0_dp + (2.0_dp*kf/m - 1.5_dp*m/kf)*atan(2.0_dp*kf/m) + m*m/(2.0_dp*kf*kf)*log(1.0_dp + 4.0_dp*kf*kf/(m*m)))
       do loopvar=1,nghl  
          if (kf(loopvar) < 0.0001) then !good cutoff to set to 0.
             u1_1(loopvar) = 0
          endif
       end do  
    end function
 
    !U_1^2 function for vector dme.
    function dme_u12(kf) result(u12)
       use hfb_solution, only : nghl
       use pnfam_constants, only : hbarc, Mpi
       implicit none
       real(dp), dimension(nghl), intent(in) :: kf
       real(dp), dimension(nghl) :: u12
       real(dp) :: m
       integer :: loopvar
       m = Mpi/hbarc
       u12 = 3.0_dp / (4.0_dp*kf*kf+m*m) * ((4.0_dp*kf*kf-m*m)/(4.0_dp*kf*kf+m*m) + (1.0_dp + m*m/(4.0_dp*kf*kf))*log(1.0_dp+4.0_dp*kf*kf/(m*m)))
       do loopvar=1,nghl  
          if (kf(loopvar) < 0.0001) then !reasonable cutoff.
             u12(loopvar) = 0 !approximation near zero.
          endif
       end do  
    end function
 
    !need a separate function to handle U_1^2/k_F^2. 
    function dme_u12_kf2(kf) result(u12)
       use hfb_solution, only : nghl
       use pnfam_constants, only : hbarc, Mpi
       implicit none
       real(dp), dimension(nghl), intent(in) :: kf
       real(dp), dimension(nghl) :: u12
       real(dp) :: m, c1, c2
       integer :: loopvar
       m = Mpi/hbarc
       u12 = 3.0_dp / (kf*kf*(4.0_dp*kf*kf+m*m)) * ((4.0_dp*kf*kf-m*m)/(4.0_dp*kf*kf+m*m) + (1.0_dp + m*m/(4.0_dp*kf*kf))*log(1.0_dp+4.0_dp*kf*kf/(m*m)))
       c1 = 30.0_dp / (m**4)
       c2 = -224.0_dp / (m**6)
       do loopvar=1,nghl  
          if (kf(loopvar) < 0.001) then !reasonable cutoff.
             u12(loopvar) = c1 + c2 * kf(loopvar)**2 !use Taylor series approx: u12 = c1 + c2 * kf^2
          endif
       end do  
    end function
 
    !U_2^1 function for vector dme.
    function dme_u21(kf) result(u21)
       use hfb_solution, only : nghl
       use pnfam_constants, only : hbarc, Mpi
       implicit none
       real(dp), dimension(nghl), intent(in) :: kf
       real(dp), dimension(nghl) :: u21
       real(dp) :: m
 
       m = Mpi/hbarc
       u21 = 1.5_dp / (kf*m) * (1.0_dp + (2.0_dp*kf/m - 0.5_dp*m/kf) * atan(2.0_dp*kf/m))
    end function
 
    !U_2^3 function for vector dme.
    function dme_u23(kf) result(u23)
       use hfb_solution, only : nghl
       use pnfam_constants, only : hbarc, Mpi
       implicit none
       real(dp), dimension(nghl), intent(in) :: kf
       real(dp), dimension(nghl) :: u23
       real(dp) :: m
 
       m = Mpi/hbarc
       u23 = 1.5_dp / (m*m) * (3.0_dp*atan(2.0_dp*kf/m) - 2.0_dp * (4.0_dp*m*kf*kf*kf + 3.0_dp*m*m*m*kf)/(4.0_dp*kf*kf + m*m)**2)
    end function
 
    !U_2^4 function for vector dme. Includes additional factors from vector current definition.
    function dme_u24(kf) result(u24)
       use hfb_solution, only : nghl
       use pnfam_constants, only : hbarc, Mpi
       implicit none
       real(dp), dimension(nghl), intent(in) :: kf
       real(dp), dimension(nghl) :: u24
       real(dp) :: m
       m = Mpi / hbarc
       u24 = kf*kf*(80.0_dp*kf**4 + 40.0_dp*kf*kf*m*m - 3.0_dp*m**4)/(4.0_dp*kf*kf+m*m)**3 + 0.75_dp*log(1.0_dp+4.0_dp*kf*kf/(m*m))
 
    end function
 
    !U_2^4 function divided by kf^4. Use taylor series expansion near kf=0. Includes factors from vector DME expression.
    function dme_u24_kf4(kf) result(u24)
       use hfb_solution, only : nghl
       use pnfam_constants, only : hbarc, Mpi
       implicit none
       real(dp), dimension(nghl), intent(in) :: kf
       real(dp), dimension(nghl) :: u24
       real(dp) :: m, c1, c2
       integer :: loopvar
       m = Mpi / hbarc
       u24 = 1.0_dp / (6.0_dp *kf*kf*kf*kf) * (kf*kf*(80.0_dp*kf**4 + 40.0_dp*kf*kf*m*m - 3.0_dp*m**4)/(4.0_dp*kf*kf+m*m)**3 + 0.75_dp*log(1.0_dp+4.0_dp*kf*kf/(m*m)))
       c1 = 35.0_dp / (3.0_dp * m**4)
       c2 = -112.0_dp / (m**6) !Taylor expansion of U_2^4 / kf**4: c1 + c2 kf^2.
       do loopvar=1,nghl  
          if (kf(loopvar) < 0.001) then !reasonable cutoff.
             u24(loopvar) = c1 + c2*kf(loopvar)**2 !use Taylor series approximation
          endif
       end do 
    end function
 
    !DME current for the axial charge term. Note: This is the wrong version (Sept 2024)
    !function dme_axial() result(rf)
    !   use hfb_solution, only : nghl
    !   use hfb_solution, only : hfb_density_coord, d2rho, tau
    !   use pnfam_constants, only : Mpi, Mn, Fpi, pi, hbarc, IT_ISOSCALAR, IT_PROTON, IT_NEUTRON
    !   implicit none
    !   real(dp), dimension(nghl) :: rho, kf, u11, u11_kf2, u1_1, rf, d2r0, tau0
    !
       ! Densities
    !   call hfb_density_coord(IT_ISOSCALAR, rho)
    !   d2r0 = d2rho(:,IT_NEUTRON)+d2rho(:,IT_PROTON)
    !   tau0 = tau(:,IT_NEUTRON)+tau(:,IT_PROTON)
 
       ! DME integrals
    !   kf = lda_kf_snm(rho) ! 1/fm
    !   u11 = dme_u11(kf) ! fm^2
    !   u11_kf2 = dme_u11_kf2(kf)
    !   u1_1 = dme_u1_1(kf) ! fm^2
 
       !adjust for the additional factor of kf included in U_1^-1 calculation.
       !according to Dr Engel, in constant density nuclear matter, only the first term involving U_1^{-1} is nonzero since the term with tau0 cancels that with 0.6
    !   rf = hbarc*Mn/(6.0_dp*Fpi*Fpi) * (u1_1 *(2.0_dp/(3.0_dp*pi*pi)) + 0.6_dp*u11*rho + u11_kf2*(0.25_dp*d2r0 - tau0))
    !end function

    function dme_axial_2() result(rf) !9/14/24: Updated dme axial charge. 
        use hfb_solution, only : nghl
        use hfb_solution, only : hfb_density_coord, d2rho, tau
        use pnfam_constants, only : Mpi, Mn, Fpi, pi, hbarc, IT_ISOSCALAR, IT_PROTON, IT_NEUTRON
        implicit none
        real(dp), dimension(nghl) :: rho, kf, u12, u12_kf2, u10, rf, d2r0, tau0, u11, u11_kf2, u1_1
        character(len=200) :: st
        logical :: exists
        integer :: loopvar

        ! Densities
        call hfb_density_coord(IT_ISOSCALAR, rho)
        d2r0 = d2rho(:,IT_NEUTRON)+d2rho(:,IT_PROTON)
        tau0 = tau(:,IT_NEUTRON)+tau(:,IT_PROTON)
  
        ! DME integrals
        kf = lda_kf_snm(rho) ! 1/fm
        
        u10 = dme_u10(kf) 
        u12 = dme_u12(kf)
        u12_kf2 = dme_u12_kf2(kf)
  
        u11 = dme_u11(kf) ! fm^2
        u11_kf2 = dme_u11_kf2(kf)
        u1_1 = dme_u1_1(kf) ! fm^2
 
        !adjust for the additional factor of kf included in U_1^-1 calculation.
        !according to Dr Engel, in constant density nuclear matter, only the first term involving U_1^{-1} is nonzero since the term with tau0 cancels that with 0.6
        !rf_olddme = hbarc*Mn/(6.0_dp*Fpi*Fpi) * (u1_1 *(2.0_dp/(3.0_dp*pi*pi)) + 0.6_dp*u11*rho + u11_kf2*(0.25_dp*d2r0 - tau0))

        !according to Dr Engel, in constant density nuclear matter, only the first term involving U_1^{-1} is nonzero since the term with tau0 cancels that with 0.6
        rf = hbarc*Mn/(6.0_dp*Fpi*Fpi) * ((u10 + 0.1_dp * u12) * rho + u12_kf2 / 6.0_dp * (0.25_dp*d2r0 - tau0))

        !Print out rf, r, z, rho for testing.

        !x(:) = 1.0_dp/y(:)
        !inquire(file="rf_axialcharge_dme.txt", exist=exists)
        !if (exists .eqv. .false.) then
        !  open(12, file = 'rf_axialcharge_dme.txt', status = 'new')
        !   !do loopvar=1,nghl  
        !   !   write(12,*) rf(loopvar)
        !   !end do  
        !   do loopvar=1,nghl  
        !      write(12,*) x(loopvar)
        !   end do  
        !   do loopvar=1,nghl  
        !      write(12,*) z(loopvar)
        !   end do  
        !   do loopvar=1,nghl  
        !      write(12,*) rho(loopvar)
        !   end do  
        !   close(12)
        !endif
        !write(st,'(a20,f10.5,a20,f10.5,a20)') 'density: ', rho(1), ' DME: ', rf(1), 'in dme.'
        !call writelog(st)

     end function
 
    !DME current for the vector current term.
    function dme_vector() result(rf)
       use hfb_solution, only : nghl, y
       use hfb_solution, only : hfb_density_coord, d2rho, tau
       use pnfam_constants, only : Mpi, Mn, Fpi, gA, hbarc, IT_ISOSCALAR, IT_PROTON, IT_NEUTRON, pi
       implicit none
       real(dp), dimension(nghl) :: rho, kf, u10, u12, u12_kf2, u22, u24, u24_kf4, rf, d2r0, tau0, r
       real(dp) :: m
       character(len=200) :: st
       logical :: exists
       integer :: loopvar
 
       m = Mpi/hbarc
       ! Define r(:) = 1/(1/rho)
       r(:) = 1.0_dp/y(:)
       ! Densities
       call hfb_density_coord(IT_ISOSCALAR, rho)
       d2r0 = d2rho(:,IT_NEUTRON)+d2rho(:,IT_PROTON)
       tau0 = tau(:,IT_NEUTRON)+tau(:,IT_PROTON)
 
       rf = 0
 
       ! DME integrals
       kf = lda_kf_snm(rho) ! 1/fm
       u10 = dme_u10(kf)
       u12 = dme_u12(kf)
       u22 = dme_u22(kf)
       u24 = dme_u24(kf)
       u12_kf2 = dme_u12_kf2(kf)
       u24_kf4 = dme_u24_kf4(kf)
 
       !extra factor of kf already included in U_1^-1.
       !rf = gA*gA*Mn*hbarc/(4.0_dp * Fpi*Fpi) * ( (u10 + 0.1_dp*u12 - m*m*u24/(30.0_dp*kf*kf))*rho + u22 &
       
       !rf = gA*gA*Mn*hbarc/(4.0_dp * Fpi*Fpi) * ( (u10 + 0.1_dp*u12)*rho + u22 - u24*kf/(60.0_dp*pi*pi))
       !rf =  (0.25_dp*d2r0 - tau0)
       ! test negative? 11/2/26
       rf = -gA*gA*Mn*hbarc/(4.0_dp * Fpi*Fpi) * ( (u10 + 0.1_dp*u12)*rho + u22 - u24*kf/(15.0_dp*pi*pi)&
       + (u12_kf2/6.0_dp - u24_kf4) * (0.25_dp*d2r0 - tau0))
 
       !constant density case: only u10, u22 terms survive, other terms cancel.
       !rf = gA*gA*Mn*hbarc/(4.0_dp * Fpi*Fpi) * (u10*rho + u22)
       !rf = gA*gA*Mn*hbarc/(4.0_dp * Fpi*Fpi) * ((u10 + 0.1_dp*u12)*rho + u22 - u24*kf/(60.0_dp*pi*pi))
       !rf = gA*gA*Mn*hbarc/(4.0_dp * Fpi*Fpi) * ((u10 + 0.1_dp*u12)*rho - kf * u24/(60.0_dp*pi*pi) + u22)
       !rf = gA*gA*Mn*hbarc/(4.0_dp * Fpi*Fpi) * ((u12_kf2/6.0_dp - u24_kf4))
 
       !try writing output to a file. check if exists first - only write once
       !inquire(file="kf_dme_test.txt", exist=exists)
       !if (exists .eqv. .false.) then
       !   open(12, file = 'kf_dme_test.txt', status = 'new')
       !   do loopvar=1,nghl  
       !      write(12,*) kf(loopvar)
       !   end do  
       !   close(12)
       !endif
       !write(st,'(a20,f10.5,a20,f10.5,a20)') 'first item in u10', u10(1), 'first item in kf', kf(1), 'in dme.'
       !call writelog(st)
       ! Full expression - multiply by 1/prefactor = -Mn.
    end function

    !November 2024: Compute the I(1,1,1,1; r) function. Described in p. 126 of Behrens, or in Evan's thesis 
    !Previously and in other works (ex. Suhonen, Schopper) we used the approximation that this was just equal to 3/2. 
    !Test out whether using the full function makes a significant difference?
    function calculate_I1111_r() result(I)
        use hfb_solution, only : nghl, y, z, hfb_npr
        implicit none
        real(dp), dimension(nghl) :: I, r, radius
        real(dp) :: nuclear_radius
        !character(len=200) :: st
        !logical :: exists
        integer :: loopvar, A
        ! Get A from hfb_npr
        A = hfb_npr(3)
        ! Calculate nuclear radius as 1.2 fm * A^1/3
        nuclear_radius = 1.2_dp * A ** (1.0_dp/3.0_dp)
        ! Define r(:) = 1/(1/rho), since y=1/rho
        r(:) = 1.0_dp/y(:)
        ! Define radius as sqrt(r^2 + z^2). Units of both are also in fm, see hfbtho_storage in hfbtho fortran files.
        radius(:) = (r**2 + z**2)**0.5_dp
        !Calculate the I function. See Behrens, 
        do loopvar=1,nghl
            if (radius(loopvar) <= nuclear_radius) then 
                I(loopvar) = 1.5_dp * (1.0_dp - 0.2_dp * radius(loopvar)**2 / (nuclear_radius**2)) 
            else 
                I(loopvar) = 1.5_dp * (nuclear_radius / radius(loopvar) - 0.2_dp * (nuclear_radius**3) / (radius(loopvar)**3))
            endif
        end do
  
        !try writing output to a file. check if exists first - only write once
        !inquire(file="I_func.txt", exist=exists)
        !if (exists .eqv. .false.) then
        !   open(12, file = 'I_func.txt', status = 'new')
        !   do loopvar=1,nghl  
        !      write(12,*) I(loopvar)
        !   end do  
        !   close(12)
        !endif
        !call writelog(st)
        ! Full expression - multiply by 1/prefactor = -Mn.
     end function
 end module pnfam_extfield