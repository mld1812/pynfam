!------------------------------------------------------------------------------
!> pnfam_extfield_2bc_fast.f90
!>
!> Full two-body currents for GT (Gamow-Teller), P (vector current), PS0 (axial charge) and the
!> spin-dipole operators RS0, RS1, RS2 (and RS0I, RS1I): the pion-exchange two-body operators contracted with the density matrix and the pairing
!> tensor of the HFB ground state. (The contact term of GT and the spin-dipole operators is only calculated here
!> if there is a regulator, see below.)
!>
!> OPERATORS. From Park et al., PRC 67, 055206 (2003), at zero momentum transfer, with r = r1-r2,
!> Y0 = exp(-m_pi*r)/(4*pi*r), tx = (tau1 x tau2)_-, and k_i = (->grad - <-grad)/(2i) for the momentum
!> of nucleon i:
!>
!>    P   = -gA^2*M/(4*Fpi^2) * tx/i * r_K * (sigma1.grad)(sigma2.grad) Y0
!>    PS0 =      +M/(4*Fpi^2) * tx/i * (sigma1+sigma2).grad Y0
!>    GT  = 1/(2*M*Fpi^2) * { -4*c3 * [tau1_- (sigma1.grad) + tau2_- (sigma2.grad)] grad_K Y0
!>             -(c4+1/4) * tx * [(sigma1 x grad)_K (sigma2.grad) - (sigma2 x grad)_K (sigma1.grad)] Y0
!>             -1/2 * tx * [k1_K (sigma2.grad) + k2_K (sigma1.grad)] Y0 }
!>
!> * P and PS0 are in the normalization of the one-body operators p_K/i and sigma.p/i. GT goes with the
!>   one-body operator -sigma*tau_-. The last term of GT is optional (two_body_current_usep).
!> * The vector current is Eq. 23 rewritten: sigma1.sigma2*y0 + S12*y2 = 3/m_pi^2 * (sigma1.grad)(sigma2.grad)Y0
!>   (without the delta function, which vanishes because of the factor r). It is equal to
!>   i[V_pi, sum_i tau_-(i) r_i], as required by current conservation.
!> * The axial charge has the opposite sign of the published Eq. 23. The sign here follows from the
!>   momentum space expressions, Eqs. B2-B5, and enhances the one-body operator.
!>
!> SPIN-DIPOLE OPERATORS. The current at momentum transfer q has the factor exp(-iq.r_i), where i is the
!> nucleon which couples to the leptons: in GT = GT(1) + GT(2) above, nucleon 1 for the terms with
!> tau2 (sigma2.grad), (sigma1 x grad)(sigma2.grad) and k1 (sigma2.grad), and nucleon 2 for the others. At first
!> order in q, the one-body operator [r sigma]_JK is therefore replaced by
!>
!>    [r sigma]_JK  ->  [r sigma]_JK - [r1 GT(1)]_JK - [r2 GT(2)]_JK
!>
!> (minus because GT goes with -sigma*tau_-), with [r a]_JK = sqrt(3) * sum_m <1m 1K-m|JK> r_m a_{K-m}.
!> The current also has a term proportional to q itself (Park et al., Eq. A5). It contributes only to J=1:
!>
!>    RS1 -> RS1 - sqrt(6)*(1+c6)/4 * 1/(2*M*Fpi^2) * tx/i * [sigma1_K (sigma2.grad) + sigma2_K (sigma1.grad)] Y0
!>
!> This is optional (with_c6). RS0I and RS1I have in addition the factor I(r_i) at the same nucleon.
!>
!> FIELDS (for beta-; for beta+ exchange p and n):
!>
!>    Gamma_ac    = sum_{bd} (J_{ab,cd} - J_{ab,dc}) rho_{db}   Omega_a - Omega_c =  K
!>    Delta(+)_ac = sum_{bd} J_{ac,bd} kappa_{bd}  (b,d = n)    Omega_a + Omega_c =  K
!>    Delta(-)_ac = sum_{bd} J_{bd,ac} kappa_{bd}  (b,d = p)    Omega_a + Omega_c = -K
!>
!> REGULATOR (optional, two_body_current_regulator = 1). Every pion-exchange and contact term is multiplied by
!> exp(-q^2/cutoff^2) in momentum space (S^2 of Park et al., Eq. 22, with the momentum transfer q between the two
!> nucleons). A gaussian stays a gaussian: mu^2 -> mu^2 + 4/cutoff^2, with the same volume integral. The
!> contact term becomes a gaussian G with volume 1 and mu = 2/cutoff,
!>
!>    GT  = 1/(2*M*Fpi^2) * cd * i*(sigma1 x sigma2)_K * tx/i * G      (cd = d1 + 2*d2),
!>
!> where each nucleon couples to the leptons with weight 1/2 (for the spin-dipole operators). Gamma and Delta
!> can have different sets of gaussians, so that only one of them is regulated (two_body_current_reg_fields).
!>
!> METHOD. For given spins, each operator is a sum of terms c*mu^(2e) dz^p D+^a D-^b G(r) for each
!> gaussian G in the fit of Y0, with D+- = d/dx +- i d/dy (r_K times a gaussian is a derivative of it),
!> which may be multiplied by the position and the momentum of one nucleon. The terms are listed in spin_terms.
!> A gaussian of r1-r2 is separable in momentum space, and the momentum integrals are done exactly
!> with a few quadrature points,
!>
!>    <ij|G|kl> = sum_q w_q F_ik(q) F_jl(-q),   F_ik(q) = <i|exp(iqr)|k>
!>
!> separately for z and for the perpendicular direction. F is known analytically. The z and the
!> perpendicular parts are then contracted with the densities one after the other, as matrix products.
!------------------------------------------------------------------------------
module pnfam_extfield_2bc_fast
   implicit none
   private
   integer, parameter :: dp = kind(1.0d0)
   real(dp), parameter :: cr2 = sqrt(2.0_dp), pi = 3.141592653589793238_dp

   integer, parameter :: none = 9 !< no position or momentum operator

   ! Isospin operators: tau_-(1), tau_-(2), (tau1 x tau2)_-/i
   integer, parameter :: iso1=1, iso2=2, isotx=3

   public :: fast_2bc_extfield, clebsch11

   !> c * mu**(2*e) * dz**p * (dx+i*dy)**a * (dx-i*dy)**b, acting on a gaussian
   type term
      real(dp) :: c = 0
      integer  :: e = 0, p = 0, a = 0, b = 0
      integer  :: v = 1        !< the nucleon (1 or 2) on which the next two act
      integer  :: r = none     !< also multiplied by the position: 0: z, 1: x+i*y, -1: x-i*y, or none
      integer  :: w = none     !< also multiplied by W = (->d - <-d):  0: Wz, 1: Wx+i*Wy, -1: Wx-i*Wy, or none
      integer  :: iso = isotx  !< isospin operator
      integer  :: part = 1     !< part of the operator. GT: 1=c3, 2=c4, 3=momentum, 4=contact. Spin-dipole: nucleon v
   end type term
   integer, parameter :: max_terms = 20

   !> Pairs (i,k) of radial states with l_i - sgn*l_k = m
   type pairlist
      integer :: n = 0, m = 0, sgn = 1
      integer, allocatable :: i(:), k(:)
      integer, allocatable :: ix(:,:) !< position of (i,k) in the list, 0 if not in the list
   end type pairlist

   type matrix
      real(dp), allocatable :: a(:,:)
   end type matrix

   type form_factor
      real(dp), allocatable :: f(:,:,:,:) !< (quadrature point, state i, state k, gaussian)
   end type form_factor

   !> Fields which were already calculated in this run (operators are needed again as cross terms)
   type saved_fields
      character(len=8) :: label = ''
      integer :: k = 0
      logical :: beta_minus = .false.
      real(dp), allocatable :: gam(:), del12(:), del21(:)
   end type saved_fields
   type(saved_fields), allocatable :: saved(:)

   !> The pairs of z quantum numbers iz = 1+z1+nzz*z2 which are needed
   type zlist
      integer :: n = 0
      integer, allocatable :: iz(:)
      integer, allocatable :: pos(:) !< position of iz in the list, 0 if not in the list
   end type zlist

   real(dp), parameter :: c6 = 5.83_dp !< The same value as in dme_spin_current_gt

   ! The kinds of contractions. dirw: direct term with a density that includes the factor I(r)
   integer, parameter :: dir=1, exc=2, plus=3, minus=4, dirw=5
   integer, parameter :: jac_of(5) = (/1,1,2,3,1/) !< field: 1=Gamma, 2=Delta(+), 3=Delta(-)
   integer, parameter :: jbd_of(5) = (/1,1,2,2,1/) !< density: 1=rho, 2=kappa

contains

   !---------------------------------------------------------------------------
   !> Two-body mean field and pairing fields of the operator op%label.
   !>
   !> P, PS0, spin-dipole: The fields are added to op%mat, op%mat12 and op%mat21. The third digit of the
   !>         two-body current mode chooses them: 1=Gamma, 2=Delta, 3=Gamma+Delta.
   !> GT:     The fields are returned in op%gam, op%del12 and op%del21, split up into the parts with c3, c4
   !>         and the nucleon momenta (use_p), WITHOUT the factors c3 and c4+1/4. Gamma is always
   !>         calculated, so that the .tbc file is complete. With a regulator, also the contact term without cd.
   !---------------------------------------------------------------------------
   subroutine fast_2bc_extfield(op, use_p, c3, c4, with_c6, weight, cd)
      use type_extfield, only : external_field
      use type_gamdel_2bc, only : gamdel_2bc, allocate_gamdel, zero_gamdel
      use type_blockmatrix, only : blockmatrix, nb, db, isstart, dqp
      use hfb_solution, only : ntx, nbx, hnr, hnz, hnl, hns, rmat, kmat, nr, nz, nl, ns, bp, bz
      use type_extfield_2bc, only : regulated
      use pnfam_constants, only : gA, Fpi, Mn, hbarc
      implicit none
      type(external_field), intent(inout) :: op
      logical, intent(in) :: use_p !< Include the terms of GT with the nucleon momenta
      ! The following are only used (and needed) for the spin-dipole operators
      real(dp), intent(in), optional :: c3, c4    !< Low-energy constants c3 and c4+1/4
      logical,  intent(in), optional :: with_c6   !< Include the term proportional to q in RS1
      real(dp), intent(in), optional :: weight(:) !< The function I(r) on the grid
      real(dp), intent(in), optional :: cd        !< Low-energy constant of the contact term (used with a regulator)

      logical  :: use_gam, use_del, momentum, dipole, weighted
      real(dp) :: pref, lec3, lec4, lec6, lecd
      ! Gaussians c*exp(-r^2/mu^2)
      integer :: ng
      real(dp), allocatable :: gmu(:), gpf(:)   !< mu and c
      logical,  allocatable :: gcontact(:)      !< contact term (true) or part of Y0 (false)
      logical,  allocatable :: gfield(:,:)      !< (field, gaussian): used for the field 1=Gamma, 2=Delta?
      integer  :: nzm, nsh, nst, nzz, nqz, nqr, npart, jj
      integer, allocatable :: irad(:,:), nrad(:), lrad(:)
      integer  :: lmax, nlval, nrmax                       !< Maximum and number of l, number of radial states per l
      integer, allocatable :: lfirst(:), lnum(:), lval(:)  !< First state and number of states for l, list of l
      real(dp), allocatable :: kz(:,:), kr(:,:)
      type(form_factor) :: fz(0:3), fr(0:8)
      type(pairlist) :: lac(-1:1,-1:1,3), lbd(-1:1,-1:1,2)
      type(zlist)    :: zac(-1:1,-1:1,3), zbd(-1:1,-1:1,5)
      type(matrix)   :: dens(-1:1,-1:1,5,3)
      type(matrix), allocatable :: field(:,:,:,:), hw(:)
      real(dp), allocatable :: f(:,:,:)
      logical :: do_mode(5)
      integer :: mode, g, isa, isc, itask, ntask, i
      integer, allocatable :: task(:,:)

      if (op%label /= 'GT') then
         if (add_saved(op%label)) return
      end if

      use_del = (op%use_2bc(3) /= 1)
      use_gam = (op%use_2bc(3) /= 2) .or. op%label == 'GT'
      momentum = .false.
      dipole = .false.
      weighted = .false.
      npart = 1
      lec3 = 1; lec4 = 1; lec6 = 0; lecd = 0

      ! Prefactors. Lengths are in fm.
      select case (op%label)
         case ('P');   pref = -gA*gA*Mn*hbarc/(4.0_dp*Fpi*Fpi)
         case ('PS0'); pref =  Mn*hbarc/(4.0_dp*Fpi*Fpi)
         case ('GT')
            pref = hbarc**3/(2.0_dp*Mn*Fpi*Fpi)
            momentum = use_p
            npart = 3
            if (regulated(1) .or. (regulated(2) .and. use_del)) npart = 4
            if (npart == 4) lecd = 1
         case ('RS0','RS1','RS2','RS0I','RS1I')
            ! RS0 and RS0I (RS1 and RS1I) are calculated together, because both are needed for the cross terms
            pref = -hbarc**3/(2.0_dp*Mn*Fpi*Fpi)
            momentum = use_p
            dipole = .true.
            read(op%label(3:3),*) jj
            weighted = (jj < 2)
            npart = 2
            lec3 = c3; lec4 = c4
            if (present(cd)) lecd = cd
            if (with_c6 .and. jj == 1) lec6 = 0.25_dp*(1.0_dp + c6)
         case default; stop 'fast_2bc_extfield: wrong operator'
      end select
      do_mode = (/use_gam, use_gam, use_del, use_del, use_gam .and. weighted/)
      if (weighted) call setup_weight

      call setup_gaussians
      call setup_basis
      call setup_densities
      call setup_form_factors

      ! Independent pieces: gaussian, type of contraction, spins of the external states
      allocate(task(4,20*ng), field(npart,5,-1:1,-1:1))
      do mode=1,5
         if (.not.do_mode(mode)) cycle
         do isa=-1,1,2
            do isc=-1,1,2
               do i=1,npart
                  allocate(field(i,mode,isa,isc)%a(zac(isa,isc,jac_of(mode))%n, lac(isa,isc,jac_of(mode))%n))
                  field(i,mode,isa,isc)%a = 0
               end do
            end do
         end do
      end do
      ntask = 0
      do g=1,ng
         do mode=1,5
            if (.not.do_mode(mode)) cycle
            if (.not.gfield(jbd_of(mode),g)) cycle ! the densities rho (kappa) belong to Gamma (Delta)
            do isa=-1,1,2
               do isc=-1,1,2
                  ntask = ntask + 1
                  task(:,ntask) = (/mode, g, isa, isc/)
               end do
            end do
         end do
      end do

      ! The results are added in a fixed order, so they don't depend on the number of threads
!$OMP PARALLEL DO ORDERED SCHEDULE(DYNAMIC) DEFAULT(SHARED) PRIVATE(itask,i,f)
      do itask=1,ntask
         call contract(task(1,itask), task(2,itask), task(3,itask), task(4,itask), f)
!$OMP ORDERED
         do i=1,npart
            field(i,task(1,itask),task(3,itask),task(4,itask))%a = &
               field(i,task(1,itask),task(3,itask),task(4,itask))%a + f(:,:,i)
         end do
!$OMP END ORDERED
         deallocate(f)
      end do
!$OMP END PARALLEL DO

      if (op%label == 'GT') then
         call new_gamdel(op%gam, size(op%mat%elem))
         call add_to_matrix(op%gam%c3d, op%mat, 1, dir, 1)
         call add_to_matrix(op%gam%c3e, op%mat, 1, exc, 1)
         call add_to_matrix(op%gam%c4d, op%mat, 2, dir, 1)
         call add_to_matrix(op%gam%c4e, op%mat, 2, exc, 1)
         call add_to_matrix(op%gam%cpd, op%mat, 3, dir, 1)
         call add_to_matrix(op%gam%cpe, op%mat, 3, exc, 1)
         if (npart == 4) call add_to_matrix(op%gam%ctd, op%mat, 4, dir, 1)
         if (npart == 4) call add_to_matrix(op%gam%cte, op%mat, 4, exc, 1)
         if (use_del) then
            call new_gamdel(op%del12, size(op%mat12%elem))
            call add_to_matrix(op%del12%c3d, op%mat12, 1, plus, 2)
            call add_to_matrix(op%del12%c4d, op%mat12, 2, plus, 2)
            call add_to_matrix(op%del12%cpd, op%mat12, 3, plus, 2)
            if (npart == 4) call add_to_matrix(op%del12%ctd, op%mat12, 4, plus, 2)
            call new_gamdel(op%del21, size(op%mat21%elem))
            call add_to_matrix(op%del21%c3d, op%mat21, 1, minus, 3)
            call add_to_matrix(op%del21%c4d, op%mat21, 2, minus, 3)
            call add_to_matrix(op%del21%cpd, op%mat21, 3, minus, 3)
            if (npart == 4) call add_to_matrix(op%del21%ctd, op%mat21, 4, minus, 3)
         end if
      else
         call save_fields
         if (.not.add_saved(op%label)) stop 'fast_2bc_extfield: field was not calculated'
      end if

   contains

      !------------------------------------------------------------------------
      !> The gaussians of Y0 without and/or with the regulator, and that of the contact term (only with it).
      !> The regulator exp(-q^2/cutoff^2) changes mu^2 to mu^2 + 4/cutoff^2.
      !------------------------------------------------------------------------
      subroutine setup_gaussians
         use pnfam_spatial_mtxels, only : nY0, Y0_mu, Y0_pf, scale_yukawa_fit
         use pnfam_setup, only : two_body_current_cutoff
         implicit none
         real(dp) :: d2
         logical  :: active(2), reg(2)
         integer  :: i
         call scale_yukawa_fit
         active = (/use_gam, use_del/)
         reg = (/regulated(1), regulated(2)/)
         ng = 0
         allocate(gmu(2*nY0+1), gpf(2*nY0+1), gcontact(2*nY0+1), gfield(2,2*nY0+1))
         gcontact = .false.
         if (any(active .and. .not.reg)) then
            do i=1,nY0
               ng = ng + 1
               gmu(ng) = Y0_mu(i); gpf(ng) = Y0_pf(i)
               gfield(:,ng) = active .and. .not.reg
            end do
         end if
         if (any(active .and. reg)) then
            d2 = 4.0_dp*(hbarc/two_body_current_cutoff)**2
            do i=1,nY0
               ng = ng + 1
               gmu(ng) = sqrt(Y0_mu(i)**2 + d2)
               gpf(ng) = Y0_pf(i)*(Y0_mu(i)/gmu(ng))**3
               gfield(:,ng) = active .and. reg
            end do
            if (lecd /= 0) then
               ng = ng + 1
               gmu(ng) = sqrt(d2)
               gpf(ng) = 1.0_dp/(sqrt(pi)*gmu(ng))**3
               gcontact(ng) = .true.
               gfield(:,ng) = active .and. reg
            end if
         end if
      end subroutine setup_gaussians

      !------------------------------------------------------------------------
      !> Keep the fields of this operator. For the spin-dipole operators with J=0,1, also those of
      !> the operator with the factor I(r).
      !------------------------------------------------------------------------
      subroutine save_fields
         implicit none
         type(saved_fields) :: s, w
         real(dp), allocatable :: x(:)
         integer :: i

         s%label = op%label; s%k = op%k; s%beta_minus = op%beta_minus
         if (dipole) s%label = op%label(1:3)
         w%label = trim(s%label)//'I'; w%k = op%k; w%beta_minus = op%beta_minus
         if (use_gam) then
            allocate(s%gam(size(op%mat%elem)), w%gam(size(op%mat%elem)), x(size(op%mat%elem)))
            s%gam = 0; w%gam = 0
            do i=1,npart
               call add_to_matrix(s%gam, op%mat, i, dir, 1)
               call add_to_matrix(s%gam, op%mat, i, exc, 1)
            end do
            if (weighted) then
               ! I(r_v) is a one-body operator which acts on the external state of the nucleon v. In the direct
               ! term, this is a and c for v=1. For v=2 it acts on the states b and d instead (dirw).
               x = 0
               call add_to_matrix(x, op%mat, 1, dir, 1)
               call multiply_weight(x, op%mat, 'l', 0.5_dp, w%gam)
               call multiply_weight(x, op%mat, 'r', 0.5_dp, w%gam)
               call add_to_matrix(w%gam, op%mat, 2, dirw, 1)
               x = 0
               call add_to_matrix(x, op%mat, 1, exc, 1)
               call multiply_weight(x, op%mat, 'l', 1.0_dp, w%gam)
               x = 0
               call add_to_matrix(x, op%mat, 2, exc, 1)
               call multiply_weight(x, op%mat, 'r', 1.0_dp, w%gam)
            end if
            deallocate(x)
         end if
         if (use_del) then
            call pairing(op%mat12, plus,  2, s%del12, w%del12)
            call pairing(op%mat21, minus, 3, s%del21, w%del21)
         end if

         if (.not.allocated(saved)) allocate(saved(0))
         saved = [saved, s]
         if (weighted) saved = [saved, w]
      end subroutine save_fields

      subroutine pairing(mat, m, jac, d, dw)
         implicit none
         type(blockmatrix), intent(in) :: mat
         integer, intent(in) :: m, jac
         real(dp), allocatable, intent(out) :: d(:), dw(:)
         real(dp) :: x(size(mat%elem))
         integer :: i
         allocate(d(size(mat%elem)), dw(size(mat%elem)))
         d = 0; dw = 0
         do i=1,npart
            x = 0
            call add_to_matrix(x, mat, i, m, jac)
            d = d + x
            if (weighted) call multiply_weight(x, mat, merge('l','r',i==1), 1.0_dp, dw)
         end do
      end subroutine pairing

      !> Add the saved fields of an operator to op. False if there are none.
      logical function add_saved(label)
         implicit none
         character(len=*), intent(in) :: label
         integer :: i
         add_saved = .false.
         if (.not.allocated(saved)) return
         do i=1,size(saved)
            if (saved(i)%label /= label .or. saved(i)%k /= op%k .or. &
                (saved(i)%beta_minus .neqv. op%beta_minus)) cycle
            if (allocated(saved(i)%gam))   op%mat%elem   = op%mat%elem   + saved(i)%gam
            if (allocated(saved(i)%del12)) op%mat12%elem = op%mat12%elem + saved(i)%del12
            if (allocated(saved(i)%del21)) op%mat21%elem = op%mat21%elem + saved(i)%del21
            add_saved = .true.
            return
         end do
      end function add_saved

      !------------------------------------------------------------------------
      !> Matrix elements of I(r) between the states of each block (in the order of the pnfam basis).
      !> Products with other operators are done as matrix products in the basis.
      !------------------------------------------------------------------------
      subroutine setup_weight
         use hfb_solution, only : wf
         implicit none
         integer :: ib, i, j, i0
         allocate(hw(nb))
         do ib=1,nb
            i0 = isstart(ib) - 1
            allocate(hw(ib)%a(db(ib),db(ib)))
            hw(ib)%a = 0
            do j=1,db(ib)
               do i=1,db(ib)
                  if (nl(i0+i) == nl(i0+j) .and. ns(i0+i) == ns(i0+j)) &
                     hw(ib)%a(i,j) = sum(wf(:,i0+i)*wf(:,i0+j)*weight)
               end do
            end do
         end do
      end subroutine setup_weight

      !> y = y + c*I*x (side='l') or c*x*I (side='r') for matrices with the block structure of mat
      subroutine multiply_weight(x, mat, side, c, y)
         implicit none
         real(dp), intent(in) :: x(:), c
         type(blockmatrix), intent(in) :: mat
         character(len=1), intent(in) :: side
         real(dp), intent(inout) :: y(:)
         integer :: ib, ic, im, nr1, nc1
         do ib=1,nb
            ic = mat%ir2c(ib)
            if (ic == 0) cycle
            im = mat%ir2m(ib); nr1 = db(ib); nc1 = db(ic)
            if (side == 'l') then
               call dgemm('n','n', nr1, nc1, nr1, c, hw(ib)%a, nr1, x(im), nr1, 1.0_dp, y(im), nr1)
            else
               call dgemm('n','n', nr1, nc1, nc1, c, x(im), nr1, hw(ic)%a, nc1, 1.0_dp, y(im), nr1)
            end if
         end do
      end subroutine multiply_weight

      subroutine new_gamdel(field, n)
         implicit none
         type(gamdel_2bc), intent(inout) :: field
         integer, intent(in) :: n
         call allocate_gamdel(field, n)
         call zero_gamdel(field)
      end subroutine new_gamdel

      !------------------------------------------------------------------------
      !> Radial states (n,l) with both signs of l, and the pairs of them that are allowed
      !> for each combination of spins
      !------------------------------------------------------------------------
      subroutine setup_basis
         implicit none
         integer :: i, l, n, s1, s2, nmx, lmx
         nzm = maxval(hnz(1:ntx)); nmx = maxval(hnr(1:ntx)); lmx = maxval(abs(hnl(1:ntx)))
         nzz = nzm + 1
         allocate(irad(0:nmx,-lmx:lmx))
         irad = 0
         do i=1,ntx
            irad(hnr(i), hnl(i)) = 1
            irad(hnr(i),-hnl(i)) = 1
         end do
         nst = sum(irad)
         allocate(nrad(nst), lrad(nst))
         i = 0
         do l=-lmx,lmx
            do n=0,nmx
               if (irad(n,l) == 0) cycle
               i = i + 1
               irad(n,l) = i; nrad(i) = n; lrad(i) = l
            end do
         end do
         nsh = maxval(2*nrad + abs(lrad))
         ! States with the same l are next to each other
         lmax = lmx
         allocate(lfirst(-lmx:lmx), lnum(-lmx:lmx))
         lfirst = 0
         do i=nst,1,-1
            lfirst(lrad(i)) = i
         end do
         do l=-lmx,lmx
            lnum(l) = count(lrad == l)
         end do
         lval = pack((/(l, l=-lmx,lmx)/), lnum > 0)
         nlval = size(lval)
         nrmax = maxval(lnum)

         ! s is twice the spin projection
         do s1=-1,1,2
            do s2=-1,1,2
               ! (a,c)
               call make_pairs(lac(s1,s2,1),  op%k-(s1-s2)/2, +1) ! Gamma
               call make_pairs(lac(s1,s2,2),  op%k-(s1+s2)/2, -1) ! Delta(+)
               call make_pairs(lac(s1,s2,3), -op%k-(s1+s2)/2, -1) ! Delta(-)
               ! (b,d)
               call make_pairs(lbd(s1,s2,1), -(s1-s2)/2, +1)      ! rho
               call make_pairs(lbd(s1,s2,2), -(s1+s2)/2, -1)      ! kappa
            end do
         end do

         ! (za,zc) which are needed (only one parity of za+zc, if the parity is conserved)
         call needed_z(op%mat, 1)
         if (use_del) call needed_z(op%mat12, 2)
         if (use_del) call needed_z(op%mat21, 3)
      end subroutine setup_basis

      subroutine needed_z(mat, jac)
         implicit none
         type(blockmatrix), intent(in) :: mat
         integer, intent(in) :: jac
         logical :: need(nzz*nzz,-1:1,-1:1)
         integer :: ib, ic, i, j, s1, s2
         need = .false.
         do ib=1,nb
            ic = mat%ir2c(ib)
            if (ic == 0) cycle
            do j=isstart(ic),isstart(ic)+db(ic)-1
               do i=isstart(ib),isstart(ib)+db(ib)-1
                  need(1+nz(i)+nzz*nz(j), ns(i), ns(j)) = .true.
               end do
            end do
         end do
         do s1=-1,1,2
            do s2=-1,1,2
               call make_zlist(zac(s1,s2,jac), need(:,s1,s2))
            end do
         end do
      end subroutine needed_z

      subroutine make_zlist(list, need)
         implicit none
         type(zlist), intent(inout) :: list
         logical, intent(in) :: need(:)
         integer :: i
         list%n = count(need)
         allocate(list%iz(list%n), list%pos(size(need)))
         list%pos = 0
         list%n = 0
         do i=1,size(need)
            if (.not.need(i)) cycle
            list%n = list%n + 1
            list%iz(list%n) = i
            list%pos(i) = list%n
         end do
      end subroutine make_zlist

      subroutine make_pairs(list, m, sgn)
         implicit none
         type(pairlist), intent(inout) :: list
         integer, intent(in) :: m, sgn
         integer :: i, k, ipass
         allocate(list%ix(nst,nst))
         list%m = m
         list%sgn = sgn
         do ipass=1,2
            list%ix = 0
            list%n = 0
            do k=1,nst
               do i=1,nst
                  if (lrad(i) - sgn*lrad(k) /= m) cycle
                  list%n = list%n + 1
                  list%ix(i,k) = list%n
                  if (ipass == 1) cycle
                  list%i(list%n) = i
                  list%k(list%n) = k
               end do
            end do
            if (ipass == 1) allocate(list%i(list%n), list%k(list%n))
         end do
      end subroutine make_pairs

      !------------------------------------------------------------------------
      !> The densities for each kind of contraction and isospin operator, as matrices (zb zd, radial
      !> states b d) for given spins of b and d. They include the isospin matrix elements, and the
      !> minus sign of the exchange term.
      !>
      !> With o = species which is destroyed (neutrons for beta-) and s = species which is created:
      !>                   tau_-(1)          tau_-(2)     (tau1 x tau2)_-/i
      !>    dir        rho_o + rho_s            0         2*(rho_o - rho_s)
      !>    exc           -rho_o             -rho_s      -2*(rho_o + rho_s)
      !>    plus          kappa_o               0            2*kappa_o
      !>    minus            0               kappa_s         2*kappa_s
      !>
      !> The states are products of oscillator functions and spinors without extra signs. The
      !> time-reversed states of HFBTHO have in addition the sign of the original spin.
      !------------------------------------------------------------------------
      subroutine setup_densities
         implicit none
         integer  :: s1, s2, ib, i0, ib0, i, j, b, d, iz, rb, rd, rbt, rdt, sb, sd, io, is, m, iso
         real(dp) :: rho(2), kap(2)
         logical  :: need(nzz*nzz)
         real(dp), allocatable :: a(:,:), h(:,:), r1(:,:), r2(:,:)

         do iso=iso1,isotx
            do m=1,5
               do s1=-1,1,2
                  do s2=-1,1,2
                     allocate(dens(s1,s2,m,iso)%a(nzz*nzz, lbd(s1,s2,jbd_of(m))%n))
                     dens(s1,s2,m,iso)%a = 0
                  end do
               end do
            end do
         end do

         io = merge(0, nbx, op%beta_minus)
         is = nbx - io
         do ib=1,nbx
            i0 = isstart(ib) - 1
            ib0 = db(ib)
            if (weighted) then
               ! (I*rho + rho*I)/2 for the direct term with I(r) at the nucleon that is contracted
               h = weight_original_order(ib)
               r1 = reshape(rmat(1:ib0*ib0, ib+io), (/ib0,ib0/))*0.25_dp
               r2 = reshape(rmat(1:ib0*ib0, ib+is), (/ib0,ib0/))*0.25_dp
               r1 = matmul(h,r1) + matmul(r1,h)
               r2 = matmul(h,r2) + matmul(r2,h)
            end if
            do j=1,ib0
               do i=1,ib0
                  d = i0+i; b = i0+j
                  rho(1) = rmat(i+(j-1)*ib0, ib+io)*0.5_dp
                  rho(2) = rmat(i+(j-1)*ib0, ib+is)*0.5_dp
                  kap(1) = kmat(i+(j-1)*ib0, ib+io)
                  kap(2) = kmat(i+(j-1)*ib0, ib+is)
                  sb = hns(b); sd = hns(d)
                  iz = 1 + hnz(b) + nzz*hnz(d)
                  rb = irad(hnr(b), hnl(b)); rbt = irad(hnr(b),-hnl(b))
                  rd = irad(hnr(d), hnl(d)); rdt = irad(hnr(d),-hnl(d))
                  ! rho_db, and rho_{dbar bbar} = rho_db
                  call add_rho( sb, sd, iz, rb,  rd,  rho)
                  call add_rho(-sb,-sd, iz, rbt, rdt, rho*sb*sd)
                  if (weighted) then
                     rho(1) = r1(i,j); rho(2) = r2(i,j)
                     call add_rho_weighted( sb, sd, iz, rb,  rd,  rho)
                     call add_rho_weighted(-sb,-sd, iz, rbt, rdt, rho*sb*sd)
                  end if
                  ! kappa_{b dbar}, and kappa_{bbar d} = -kappa_{b dbar}
                  call add_kappa( sb,-sd, iz, rb,  rdt,  kap*sd)
                  call add_kappa(-sb, sd, iz, rbt, rd,  -kap*sb)
               end do
            end do
         end do

         ! Keep only the (zb,zd) which contribute
         do m=1,5
            do s1=-1,1,2
               do s2=-1,1,2
                  do i=1,nzz*nzz
                     need(i) = any(dens(s1,s2,m,iso1)%a(i,:) /= 0) .or. any(dens(s1,s2,m,iso2)%a(i,:) /= 0) &
                          .or. any(dens(s1,s2,m,isotx)%a(i,:) /= 0)
                  end do
                  call make_zlist(zbd(s1,s2,m), need)
                  do iso=iso1,isotx
                     a = dens(s1,s2,m,iso)%a(zbd(s1,s2,m)%iz,:)
                     call move_alloc(a, dens(s1,s2,m,iso)%a)
                  end do
               end do
            end do
         end do
      end subroutine setup_densities

      subroutine add_rho(s1, s2, iz, r1, r2, x)
         implicit none
         integer,  intent(in) :: s1, s2, iz, r1, r2
         real(dp), intent(in) :: x(2)
         integer :: ip
         ip = lbd(s1,s2,1)%ix(r1,r2)
         dens(s1,s2,dir,iso1 )%a(iz,ip) = dens(s1,s2,dir,iso1 )%a(iz,ip) + x(1) + x(2)
         dens(s1,s2,dir,isotx)%a(iz,ip) = dens(s1,s2,dir,isotx)%a(iz,ip) + 2*(x(1) - x(2))
         dens(s1,s2,exc,iso1 )%a(iz,ip) = dens(s1,s2,exc,iso1 )%a(iz,ip) - x(1)
         dens(s1,s2,exc,iso2 )%a(iz,ip) = dens(s1,s2,exc,iso2 )%a(iz,ip) - x(2)
         dens(s1,s2,exc,isotx)%a(iz,ip) = dens(s1,s2,exc,isotx)%a(iz,ip) - 2*(x(1) + x(2))
      end subroutine add_rho

      subroutine add_rho_weighted(s1, s2, iz, r1, r2, x)
         implicit none
         integer,  intent(in) :: s1, s2, iz, r1, r2
         real(dp), intent(in) :: x(2)
         integer :: ip
         ip = lbd(s1,s2,1)%ix(r1,r2)
         dens(s1,s2,dirw,iso1 )%a(iz,ip) = dens(s1,s2,dirw,iso1 )%a(iz,ip) + x(1) + x(2)
         dens(s1,s2,dirw,isotx)%a(iz,ip) = dens(s1,s2,dirw,isotx)%a(iz,ip) + 2*(x(1) - x(2))
      end subroutine add_rho_weighted

      !> Matrix of I(r) for the block ib (Omega > 0) in the original order of the HFBTHO basis
      function weight_original_order(ib) result(h)
         implicit none
         integer, intent(in) :: ib
         real(dp) :: h(db(ib),db(ib))
         integer :: i, j, i0, pos(db(ib))
         i0 = isstart(ib) - 1
         do j=1,db(ib)
            do i=1,db(ib)
               if (nr(i0+i) == hnr(i0+j) .and. nz(i0+i) == hnz(i0+j) .and. &
                   nl(i0+i) == hnl(i0+j) .and. ns(i0+i) == hns(i0+j)) pos(j) = i
            end do
         end do
         h = hw(ib)%a(pos,pos)
      end function weight_original_order

      subroutine add_kappa(s1, s2, iz, r1, r2, x)
         implicit none
         integer,  intent(in) :: s1, s2, iz, r1, r2
         real(dp), intent(in) :: x(2)
         integer :: ip
         ip = lbd(s1,s2,2)%ix(r1,r2)
         dens(s1,s2,plus, iso1 )%a(iz,ip) = dens(s1,s2,plus, iso1 )%a(iz,ip) + x(1)
         dens(s1,s2,plus, isotx)%a(iz,ip) = dens(s1,s2,plus, isotx)%a(iz,ip) + 2*x(1)
         dens(s1,s2,minus,iso2 )%a(iz,ip) = dens(s1,s2,minus,iso2 )%a(iz,ip) + x(2)
         dens(s1,s2,minus,isotx)%a(iz,ip) = dens(s1,s2,minus,isotx)%a(iz,ip) + 2*x(2)
      end subroutine add_kappa

      !------------------------------------------------------------------------
      !> Quadrature points and form factors for each gaussian. The square root of the weights is
      !> included in the form factors. fz(n), fr(n) are the matrix elements <i|O exp(iqr)|k> with the operator
      !> O of the index n (see z_index, r_index): 1, position, momentum W (see type term), or both.
      !------------------------------------------------------------------------
      subroutine setup_form_factors
         implicit none
         integer  :: g, q, i, k, n, m
         real(dp) :: a, mu2, y, wt
         real(dp), allocatable :: x(:), w(:), ell(:,:)
         logical  :: need_z(0:3), need_r(0:8)

         need_z = .false.; need_z(0) = .true.
         need_r = .false.; need_r(0) = .true.
         if (dipole) then
            do m=max(-1,op%k-1),min(1,op%k+1) ! position component m, current component K-m
               need_z(z_index(m,none)) = .true.
               need_r(r_index(m,none)) = .true.
               if (.not.momentum) cycle
               need_z(z_index(m,op%k-m)) = .true.
               need_r(r_index(m,op%k-m)) = .true.
            end do
         else if (momentum) then
            need_z(z_index(none,op%k)) = .true.
            need_r(r_index(none,op%k)) = .true.
         end if

         ! z: int_0^inf dk/pi sqrt(pi)*mu*exp(-(k*mu)^2/4) k^p F_ik F_jl
         ! F_ik is i^(|i-k|+n) times a real function, if the operator has n factors z and Wz.
         ! These factors are in z_matrix.
         nqz = nzm + 2   ! half of the points, exact for polynomials up to degree 4*nzm+7
         allocate(kz(nqz,ng), x(2*nqz), w(2*nqz), ell(0:nzm+2,0:nzm+2))
         do n=0,3
            if (need_z(n)) allocate(fz(n)%f(nqz,0:nzm,0:nzm,ng))
         end do
         call gauss_hermite(2*nqz, x, w)
         do g=1,ng
            mu2 = gmu(g)**2
            a = 0.5_dp*bz*bz + 0.25_dp*mu2
            do q=1,nqz
               kz(q,g) = x(nqz+q)/sqrt(a)
               y = 0.5_dp*(kz(q,g)*bz)**2
               call laguerre_functions(nzm+2, y, ell)
               wt = sqrt(w(nqz+q)*exp(-0.25_dp*mu2*kz(q,g)**2)*gmu(g)/sqrt(pi*a))
               do n=0,3
                  if (.not.need_z(n)) cycle
                  do k=0,nzm
                     do i=0,nzm
                        fz(n)%f(q,i,k,g) = wt*z_form(mod(n,2)==1, n/2==1, i, k, bz, ell)
                     end do
                  end do
               end do
            end do
         end do
         deallocate(x, w, ell)

         ! Perpendicular: int k dk/(2*pi) pi*mu^2*exp(-(k*mu)^2/4) k^(a+b) F_ik F_jl
         ! F_ik is i^m*exp(-i*m*phi) times a real function with m=l_i-l_k (the integral of
         ! R_i*R_k*J_m(k*r)), and m=l_i-l_k-n if the operator raises l by n. These factors are in radial_matrix.
         nqr = nsh + 3   ! exact for polynomials in k^2 up to degree 2*nsh+5
         allocate(kr(nqr,ng), x(nqr), w(nqr), ell(0:nsh+2,0:nsh+2))
         do n=0,8
            if (need_r(n)) allocate(fr(n)%f(nqr,nst,nst,ng))
         end do
         call gauss_laguerre(nqr, x, w)
!$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(DYNAMIC) DEFAULT(SHARED) PRIVATE(g,q,n,i,k,mu2,a,y,wt,ell)
         do g=1,ng
            do q=1,nqr
               mu2 = gmu(g)**2
               a = 0.5_dp*bp*bp + 0.25_dp*mu2
               kr(q,g) = sqrt(x(q)/a)
               y = 0.25_dp*(kr(q,g)*bp)**2
               call laguerre_functions(nsh+2, y, ell)
               wt = sqrt(w(q)*exp(-0.25_dp*mu2*kr(q,g)**2)*mu2/(4.0_dp*a))
               do n=0,8
                  if (.not.need_r(n)) cycle
                  do k=1,nst
                     do i=1,nst
                        fr(n)%f(q,i,k,g) = wt*(-1)**(nrad(i)+nrad(k)) &
                           *radial_form(l_shift(mod(n,3)), l_shift(n/3), nplus(i), nminus(i), nplus(k), nminus(k), bp, ell)
                     end do
                  end do
               end do
            end do
         end do
!$OMP END PARALLEL DO
      end subroutine setup_form_factors

      !> Index of the z form factor: 0: 1, 1: z, 2: Wz, 3: both (for position and momentum components r,w)
      pure integer function z_index(r, w)
         integer, intent(in) :: r, w
         z_index = merge(1,0,r==0) + merge(2,0,w==0)
      end function z_index

      !> Index of the radial form factor: n + 3*m, with n (m) = 0: 1 or z, 1: x+iy, 2: x-iy for the position (momentum)
      pure integer function r_index(r, w)
         integer, intent(in) :: r, w
         r_index = merge(1,0,r==1) + merge(2,0,r==-1) + 3*(merge(1,0,w==1) + merge(2,0,w==-1))
      end function r_index

      !> Numbers of quanta with positive and negative angular momentum in a radial state
      integer function nplus(i)
         integer, intent(in) :: i
         nplus = nrad(i) + max(lrad(i),0)
      end function nplus

      integer function nminus(i)
         integer, intent(in) :: i
         nminus = nrad(i) - min(lrad(i),0)
      end function nminus

      !------------------------------------------------------------------------
      !> The contribution of one gaussian to the field for states a,c with twice the spins sa,sc,
      !> as a matrix (za zc, radial states a c, part of the operator)
      !------------------------------------------------------------------------
      subroutine contract(m, g, sa, sc, f)
         implicit none
         integer, intent(in) :: m, g, sa, sc
         real(dp), allocatable, intent(out) :: f(:,:,:)
         integer :: sb, sd, it, jt, nt, jac, jbd, nac, nbd, mac, mbd
         type(term) :: t(max_terms)
         logical :: done(max_terms)
         real(dp), allocatable :: rm(:,:), zm(:,:), zd(:,:)

         jac = jac_of(m)
         jbd = jbd_of(m)
         nac = lac(sa,sc,jac)%n
         mac = zac(sa,sc,jac)%n
         allocate(f(mac,nac,npart))
         f = 0
         do sb=-1,1,2
            do sd=-1,1,2
               nbd = lbd(sb,sd,jbd)%n
               mbd = zbd(sb,sd,m)%n
               if (nac == 0 .or. nbd == 0 .or. mac == 0 .or. mbd == 0) cycle
               select case (m)
                  case (dir,dirw); call terms(g, sa,sc, sb,sd, nt, t)
                  case (exc);      call terms(g, sa,sd, sb,sc, nt, t)
                  case (plus);     call terms(g, sa,sb, sc,sd, nt, t)
                  case (minus);    call terms(g, sb,sa, sd,sc, nt, t)
               end select
               done = .false.
               do it=1,nt
                  ! Combinations that are zero for any density
                  if (t(it)%iso == iso2 .and. (m == dir .or. m == dirw .or. m == plus)) done(it) = .true.
                  if (t(it)%iso == iso1 .and. m == minus) done(it) = .true.
                  if (m == dirw .and. t(it)%v /= 2) done(it) = .true.
               end do
               if (all(done(1:nt))) cycle
               allocate(rm(nbd,nac), zm(mac,mbd), zd(mac,nbd))
               do it=1,nt
                  if (done(it)) cycle
                  ! Terms which differ only in the radial part are done together
                  rm = 0
                  do jt=it,nt
                     if (done(jt)) cycle
                     if (.not.same_z(t(it), t(jt))) cycle
                     call add_radial_matrix(m, g, t(jt), pref*gpf(g)*t(jt)%c*gmu(g)**(2*t(jt)%e), &
                                            lac(sa,sc,jac), lbd(sb,sd,jbd), rm)
                     done(jt) = .true.
                  end do
                  call z_matrix(m, g, t(it), zac(sa,sc,jac), zbd(sb,sd,m), zm)
                  call dgemm('n','n', mac, nbd, mbd, 1.0_dp, zm, mac, &
                             dens(sb,sd,m,t(it)%iso)%a, mbd, 0.0_dp, zd, mac)
                  call dgemm('n','n', mac, nac, nbd, 1.0_dp, &
                             zd, mac, rm, nbd, 1.0_dp, f(1,1,t(it)%part), mac)
               end do
               deallocate(rm, zm, zd)
            end do
         end do
      end subroutine contract

      subroutine terms(g, s1, s1k, s2, s2k, nt, t)
         implicit none
         integer, intent(in) :: g, s1, s1k, s2, s2k
         integer, intent(out) :: nt
         type(term), intent(out) :: t(max_terms)
         if (gcontact(g)) then
            call contact_terms(op%label, op%k, lecd, s1, s1k, s2, s2k, nt, t)
         else
            call spin_terms(op%label, op%k, momentum, lec3, lec4, lec6, s1, s1k, s2, s2k, nt, t)
         end if
      end subroutine terms

      !> Do two terms have the same z part, isospin operator and part of the operator?
      logical function same_z(x, y)
         implicit none
         type(term), intent(in) :: x, y
         integer :: nx, ny
         nx = z_index(x%r,x%w); ny = z_index(y%r,y%w)
         same_z = x%p == y%p .and. x%iso == y%iso .and. x%part == y%part .and. nx == ny &
            .and. (x%v == y%v .or. nx == 0)
      end function same_z

      !------------------------------------------------------------------------
      !> The z part of the matrix element <i j| t |k l> as a matrix (za zc, zb zd), with
      !>    dir: ijkl = abcd,   exc: ijkl = abdc,   plus: ijkl = acbd,   minus: ijkl = bdac
      !------------------------------------------------------------------------
      subroutine z_matrix(m, g, t, lz1, lz2, zm)
         implicit none
         integer,     intent(in)  :: m, g
         type(term),  intent(in)  :: t
         type(zlist), intent(in)  :: lz1, lz2
         real(dp),    intent(out) :: zm(lz1%n, lz2%n)
         integer  :: iac, ibd, a, b, c, d, i, j, k, l, n1, n2, p1, p2, ph
         real(dp) :: kp(nqz)
         kp = kz(:,g)**t%p
         n1 = 0; n2 = 0
         if (t%v == 1) n1 = z_index(t%r, t%w)
         if (t%v == 2) n2 = z_index(t%r, t%w)
         p1 = mod(n1,2) + n1/2 ! number of operators
         p2 = mod(n2,2) + n2/2
         do ibd=1,lz2%n
            b = mod(lz2%iz(ibd)-1, nzz); d = (lz2%iz(ibd)-1)/nzz
            do iac=1,lz1%n
               a = mod(lz1%iz(iac)-1, nzz); c = (lz1%iz(iac)-1)/nzz
               if (mod(a+b+c+d+t%p+p1+p2, 2) /= 0) then
                  zm(iac,ibd) = 0
                  cycle
               end if
               select case (m)
                  case (dir,dirw); i=a; j=b; k=c; l=d
                  case (exc);      i=a; j=b; k=d; l=c
                  case (plus);     i=a; j=c; k=b; l=d
                  case (minus);    i=b; j=d; k=a; l=c
               end select
               ph = t%p + abs(i-k)+p1 - abs(j-l)-p2
               zm(iac,ibd) = sgn2(ph)*sum(kp*fz(n1)%f(:,i,k,g)*fz(n2)%f(:,j,l,g))
            end do
         end do
      end subroutine z_matrix

      !------------------------------------------------------------------------
      !> Add coef times the radial part of <i j| t |k l> to a matrix (radial states b d, a c).
      !> For given l_a and l_b all four l are fixed, and the elements for all radial quantum numbers are
      !> one matrix product (sum over the quadrature points) of the form factors of (i,k) and (j,l).
      !------------------------------------------------------------------------
      subroutine add_radial_matrix(m, g, t, coef, pac, pbd, rm)
         implicit none
         integer,        intent(in)    :: m, g
         type(term),     intent(in)    :: t
         real(dp),       intent(in)    :: coef
         type(pairlist), intent(in)    :: pac, pbd
         real(dp),       intent(inout) :: rm(pbd%n, pac%n)
         integer  :: l1, l2, la, lb, lc, ld, i, j, k, l, n1, n2, m1, m2, q, n
         integer  :: a, b, c, d, na, nb, nc, nd, iac, ibd, ibd0
         integer  :: i0(4), ni(4), o(4), s(4), p(4)
         real(dp) :: kp(nqr)
         real(dp) :: f1(nqr*nrmax*nrmax), f2(nqr*nrmax*nrmax), x(nrmax**4)

         n1 = 0; n2 = 0
         if (t%v == 1) n1 = r_index(t%r, t%w)
         if (t%v == 2) n2 = r_index(t%r, t%w)
         ! The position of i,j,k,l in the list a,b,c,d
         select case (m)
            case (dir,dirw); o = (/1,2,3,4/)
            case (exc);      o = (/1,2,4,3/)
            case (plus);     o = (/1,3,2,4/)
            case (minus);    o = (/2,4,1,3/)
         end select
         do l1=1,nlval
            la = lval(l1)
            lc = pac%sgn*(la - pac%m)
            if (abs(lc) > lmax) cycle
            if (lnum(lc) == 0) cycle
            do l2=1,nlval
               lb = lval(l2)
               ld = pbd%sgn*(lb - pbd%m)
               if (abs(ld) > lmax) cycle
               if (lnum(ld) == 0) cycle
               p = (/la,lb,lc,ld/)
               i0 = lfirst(p(o)); ni = lnum(p(o)) ! states i,j,k,l
               m1 = p(o(1)) - p(o(3)) - l_shift(mod(n1,3)) - l_shift(n1/3)
               m2 = p(o(2)) - p(o(4)) - l_shift(mod(n2,3)) - l_shift(n2/3)
               if (m1+m2 /= t%a-t%b) stop 'fast_2bc_extfield: angular momentum not conserved'
               kp = coef*sgn2(t%a+t%b+m1-m2)*kr(:,g)**(t%a+t%b)
               n = 0
               do k=i0(3),i0(3)+ni(3)-1
                  do i=i0(1),i0(1)+ni(1)-1
                     do q=1,nqr
                        f1(n+q) = kp(q)*fr(n1)%f(q,i,k,g)
                     end do
                     n = n + nqr
                  end do
               end do
               n = 0
               do l=i0(4),i0(4)+ni(4)-1
                  do j=i0(2),i0(2)+ni(2)-1
                     do q=1,nqr
                        f2(n+q) = fr(n2)%f(q,j,l,g)
                     end do
                     n = n + nqr
                  end do
               end do
               call dgemm('t','n', ni(1)*ni(3), ni(2)*ni(4), nqr, 1.0_dp, f1, nqr, f2, nqr, 0.0_dp, x, ni(1)*ni(3))
               ! Position of an element in x for states a,b,c,d counted from 0. In the lists of pairs, those with
               ! the same l are next to each other, with the first state running fastest.
               s(o) = (/1, ni(1)*ni(3), ni(1), ni(1)*ni(3)*ni(2)/)
               na = lnum(la); nb = lnum(lb); nc = lnum(lc); nd = lnum(ld)
               iac = pac%ix(lfirst(la),lfirst(lc)); ibd0 = pbd%ix(lfirst(lb),lfirst(ld))
               do c=0,nc-1
                  do a=0,na-1
                     ibd = ibd0
                     do d=0,nd-1
                        n = 1 + a*s(1) + c*s(3) + d*s(4)
                        do b=0,nb-1
                           rm(ibd+b,iac) = rm(ibd+b,iac) + x(n+b*s(2))
                        end do
                        ibd = ibd + nb
                     end do
                     iac = iac + 1
                  end do
               end do
            end do
         end do
      end subroutine add_radial_matrix

      !------------------------------------------------------------------------
      !> Add one part of the field to a vector with the storage order of the block matrix mat
      !------------------------------------------------------------------------
      subroutine add_to_matrix(elem, mat, part, m, jac)
         implicit none
         real(dp), intent(inout) :: elem(:)
         type(blockmatrix), intent(in) :: mat
         integer, intent(in) :: part, m, jac
         integer  :: ib, ic, i, j, ia1, ic1, ipt, iz, ip, sa, sc
         do ib=1,nb
            ic = mat%ir2c(ib)
            if (ic == 0) cycle
            do j=1,db(ic)
               ic1 = isstart(ic) - 1 + j
               do i=1,db(ib)
                  ia1 = isstart(ib) - 1 + i
                  ipt = mat%ir2m(ib) - 1 + i + (j-1)*db(ib)
                  sa = ns(ia1); sc = ns(ic1)
                  iz = zac(sa,sc,jac)%pos(1 + nz(ia1) + nzz*nz(ic1))
                  ip = lac(sa,sc,jac)%ix(irad(nr(ia1),nl(ia1)), irad(nr(ic1),nl(ic1)))
                  elem(ipt) = elem(ipt) + field(part,m,sa,sc)%a(iz,ip)*phase(ia1)*phase(ic1)
               end do
            end do
         end do
      end subroutine add_to_matrix

      !> Sign of the time-reversed basis states (-1 if the original spin is down)
      integer function phase(i)
         integer, intent(in) :: i
         phase = 1
         if (i > dqp/2 .and. ns(i) > 0) phase = -1
      end function phase

   end subroutine fast_2bc_extfield

   !> i**n for even n (also negative)
   pure real(dp) function sgn2(n)
      integer, intent(in) :: n
      sgn2 = real(1 - 2*modulo(n/2, 2), dp)
   end function sgn2

   !> Change of l by the operators 0: 1, 1: x+iy, 2: x-iy
   pure integer function l_shift(n)
      integer, intent(in) :: n
      l_shift = merge(1,0,n==1) - merge(1,0,n==2)
   end function l_shift

   !---------------------------------------------------------------------------
   !> z form factor <i| O exp(iqz) |k> with O = 1, z (if pos), Wz (if mom), or both, without the phase
   !> i^(|i-k|+number of operators). Wz is d/dz acting to the right minus d/dz acting to the left. With
   !>    z |n>    = [sqrt(n)|n-1> + sqrt(n+1)|n+1>]*b/sqrt(2)
   !>    d/dz |n> = [sqrt(n)|n-1> - sqrt(n+1)|n+1>]/(b*sqrt(2))
   !---------------------------------------------------------------------------
   pure recursive real(dp) function z_form(pos, mom, i, k, b, ell) result(f)
      logical, intent(in) :: pos, mom
      integer, intent(in) :: i, k
      real(dp), intent(in) :: b, ell(0:,0:)
      if (mom) then
         f = (-sqrt(k+1.0_dp)*form(i,k+1) + sqrt(i+1.0_dp)*form(i+1,k))/(b*cr2)
         if (k > 0) f = f + sqrt(real(k,dp))*form(i,k-1)/(b*cr2)
         if (i > 0) f = f - sqrt(real(i,dp))*form(i-1,k)/(b*cr2)
      else if (pos) then
         f = sqrt(i+1.0_dp)*form(i+1,k)*b/cr2
         if (i > 0) f = f + sqrt(real(i,dp))*form(i-1,k)*b/cr2
      else
         f = ell(i,k)
      end if
   contains
      !> The form factor with one operator less for other states, with the phase relative to that of f
      pure recursive real(dp) function form(i1, k1)
         integer, intent(in) :: i1, k1
         form = sgn2(abs(i1-k1) - abs(i-k) - 1)*z_form(pos .and. mom, .false., i1, k1, b, ell)
      end function form
   end function z_form

   !---------------------------------------------------------------------------
   !> Radial form factor <i| O exp(iqr) |k> for states with ip,im and kp,km quanta with positive and
   !> negative angular momentum. O is the product of the position x+iy (pos=1), x-iy (pos=-1) or 1 (pos=0),
   !> and the momentum Wx+i*Wy (mom=1), Wx-i*Wy (mom=-1) or 1 (mom=0). The factor i^m*exp(-i*m*phi) is not
   !> included, with m = l_i-l_k-pos-mom. With
   !>    (dx+i*dy)|p,m> = [sqrt(m)|p,m-1> - sqrt(p+1)|p+1,m>]/b   (x+i*y)|p,m> = [sqrt(m)|p,m-1> + sqrt(p+1)|p+1,m>]*b
   !>    (dx-i*dy)|p,m> = [sqrt(p)|p-1,m> - sqrt(m+1)|p,m+1>]/b   (x-i*y)|p,m> = [sqrt(p)|p-1,m> + sqrt(m+1)|p,m+1>]*b
   !> (acting to the left on <i|, it is the other one of the two that acts on |i>)
   !---------------------------------------------------------------------------
   pure recursive real(dp) function radial_form(pos, mom, ip, im, kp, km, b, ell) result(f)
      integer, intent(in) :: pos, mom, ip, im, kp, km
      real(dp), intent(in) :: b, ell(0:,0:)
      f = 0
      if (min(ip,im,kp,km) < 0) return
      if (mom == 1) then
         f = ( sqrt(real(km,dp))*radial_form(pos,0,ip,im,kp,km-1,b,ell) - sqrt(kp+1.0_dp)*radial_form(pos,0,ip,im,kp+1,km,b,ell) &
             - sqrt(real(ip,dp))*radial_form(pos,0,ip-1,im,kp,km,b,ell) + sqrt(im+1.0_dp)*radial_form(pos,0,ip,im+1,kp,km,b,ell))/b
      else if (mom == -1) then
         f = ( sqrt(real(kp,dp))*radial_form(pos,0,ip,im,kp-1,km,b,ell) - sqrt(km+1.0_dp)*radial_form(pos,0,ip,im,kp,km+1,b,ell) &
             - sqrt(real(im,dp))*radial_form(pos,0,ip,im-1,kp,km,b,ell) + sqrt(ip+1.0_dp)*radial_form(pos,0,ip+1,im,kp,km,b,ell))/b
      else if (pos == 1) then
         f = b*(sqrt(real(ip,dp))*radial_form(0,0,ip-1,im,kp,km,b,ell) + sqrt(im+1.0_dp)*radial_form(0,0,ip,im+1,kp,km,b,ell))
      else if (pos == -1) then
         f = b*(sqrt(real(im,dp))*radial_form(0,0,ip,im-1,kp,km,b,ell) + sqrt(ip+1.0_dp)*radial_form(0,0,ip+1,im,kp,km,b,ell))
      else
         f = sgn2(abs(ip-kp) + abs(im-km) - (ip-im-kp+km))*ell(ip,kp)*ell(im,km)
      end if
   end function radial_form

   !---------------------------------------------------------------------------
   !> sqrt(3) times the Clebsch-Gordan coefficient <1 m 1 n|J m+n>
   !---------------------------------------------------------------------------
   pure real(dp) function clebsch11(J, m, n) result(c)
      integer, intent(in) :: J, m, n
      c = 0
      if (abs(m) > 1 .or. abs(n) > 1 .or. abs(m+n) > J) return
      select case (J)
         case (0); c = merge(-1.0_dp, 1.0_dp, m == 0)
         case (1); c = sqrt(1.5_dp)*sign(1, m-n)
                   if (m == n) c = 0
         case (2)
            select case (abs(m+n))
               case (0); c = merge(sqrt(2.0_dp), sqrt(0.5_dp), m == 0)
               case (1); c = sqrt(1.5_dp)
               case (2); c = sqrt(3.0_dp)
            end select
      end select
   end function clebsch11

   !---------------------------------------------------------------------------
   !> The spin matrix element <s1 s2| O |s1k s2k> (s = twice the spin projection) of the K component
   !> of the two-body operators at the top of this file, for a gaussian G = exp(-r^2/mu^2) instead of Y0,
   !> as a sum of derivatives of G. The overall prefactors are not included. c3, c4 and c6 are factors for
   !> the terms with these low-energy constants (GT: 1, spin-dipole: c3, c4+1/4 and (1+c6)/4).
   !---------------------------------------------------------------------------
   subroutine spin_terms(label, K, momentum, c3, c4, c6, s1, s1k, s2, s2k, nt, t)
      implicit none
      character(len=*), intent(in) :: label
      integer, intent(in) :: K, s1, s1k, s2, s2k
      logical, intent(in) :: momentum
      real(dp), intent(in) :: c3, c4, c6
      integer, intent(out) :: nt
      type(term), intent(out) :: t(max_terms)
      type(term) :: d1, d2, d
      logical :: diag1, diag2
      integer :: J, m
      real(dp) :: cr

      nt = 0
      d1 = sigma_grad(s1, s1k)
      d2 = sigma_grad(s2, s2k)
      diag1 = (s1 == s1k)
      diag2 = (s2 == s2k)

      select case (label)
         case ('PS0') ! (sigma1+sigma2).grad G
            if (diag1 .and. diag2) then
               d1%c = d1%c + d2%c ! both are d/dz
               call add_term(d1)
            else if (diag2) then
               call add_term(d1)
            else if (diag1) then
               call add_term(d2)
            end if

         case ('P')   ! r_K (sigma1.grad)(sigma2.grad) G
            d = product(1.0_dp, d1, d2)
            ! r_K*d(G) = d(r_K*G) - [d,r_K]G, and r_K*G is -mu^2/2 times the derivative of G.
            ! With r_{+1} = -(x+iy)/sqrt(2), r_{-1} = (x-iy)/sqrt(2)
            select case (K)
               case (0)
                  call add_term(term(-0.5_dp*d%c, 1, d%p+1, d%a, d%b))
                  call add_term(term(-d%c*d%p, 0, d%p-1, d%a, d%b))
               case (1)
                  call add_term(term(d%c/(2.0_dp*cr2), 1, d%p, d%a+1, d%b))
                  call add_term(term(d%c*cr2*d%b, 0, d%p, d%a, d%b-1))
               case (-1)
                  call add_term(term(-d%c/(2.0_dp*cr2), 1, d%p, d%a, d%b+1))
                  call add_term(term(-d%c*cr2*d%a, 0, d%p, d%a-1, d%b))
            end select

         case ('GT')
            call add_gt(K, 1.0_dp, none)

         case ('RS0','RS1','RS2','RS0I','RS1I')
            ! sqrt(3)*sum_m <1m 1K-m|JK> [r1_m GT(1)_{K-m} + r2_m GT(2)_{K-m}], with r_{+-1} = -+(x+-iy)/sqrt(2)
            ! (the minus sign relative to the one-body operator is in the prefactor)
            read(label(3:3),*) J
            do m=-1,1
               cr = clebsch11(J, m, K-m)
               if (cr == 0.0_dp) cycle
               if (m /= 0) cr = -m*cr/cr2
               call add_gt(K-m, cr, m)
            end do
            ! Term proportional to q, sqrt(6)*(1+c6)/4*[sigma1_K (sigma2.grad) + sigma2_K (sigma1.grad)] G
            if (c6 /= 0.0_dp) then
               cr = sqrt(6.0_dp)*c6
               if (pauli(s1,s1k) /= 0) call add_term(product(cr*pauli(s1,s1k), one(), d2), isotx, 1, 1)
               if (pauli(s2,s2k) /= 0) call add_term(product(cr*pauli(s2,s2k), one(), d1), isotx, 2, 2)
            end if
      end select

   contains

      !------------------------------------------------------------------------
      !> The component N of the GT operator, multiplied by c and by the position component r (or none) of
      !> the nucleon which couples to the leptons
      !------------------------------------------------------------------------
      subroutine add_gt(N, c, r)
         integer,  intent(in) :: N, r
         real(dp), intent(in) :: c
         type(term) :: x
         real(dp) :: cw
         ! c3: -4*[tau_-(1) (sigma1.grad) + tau_-(2) (sigma2.grad)] grad_N G
         if (diag2) call add_term(product(-4.0_dp*c3*c, grad_k(N), d1), iso1, 1, 2, r)
         if (diag1) call add_term(product(-4.0_dp*c3*c, grad_k(N), d2), iso2, 1, 1, r)
         ! c4: -(tau1 x tau2)_-/i * [i(sigma1 x grad)_N (sigma2.grad) - i(sigma2 x grad)_N (sigma1.grad)] G
         call add_term(product(-c4*c, sigma_cross_grad(N,s1,s1k), d2), isotx, 2, 1, r)
         call add_term(product(+c4*c, sigma_cross_grad(N,s2,s2k), d1), isotx, 2, 2, r)
         ! momentum: -1/2 (tau1 x tau2)_- [k1_N (sigma2.grad) + k2_N (sigma1.grad)] G with k = W/(2i)
         if (momentum) then
            cw = -0.25_dp*c
            if (N ==  1) cw = +0.25_dp*c/cr2 ! W_{+1} = -(Wx+i*Wy)/sqrt(2)
            if (N == -1) cw = -0.25_dp*c/cr2 ! W_{-1} = +(Wx-i*Wy)/sqrt(2)
            x = d2; x%c = cw*d2%c; x%w = N
            if (diag1) call add_term(x, isotx, 3, 1, r)
            x = d1; x%c = cw*d1%c; x%w = N
            if (diag2) call add_term(x, isotx, 3, 2, r)
         end if
      end subroutine add_gt

      !> <s| sigma_K |sk>
      pure real(dp) function pauli(s, sk)
         integer, intent(in) :: s, sk
         pauli = 0
         if (K == 0 .and. s == sk) pauli = s
         if (K /= 0 .and. s-sk == 2*K) pauli = -K*cr2
      end function pauli

      pure type(term) function one()
         one = term(1.0_dp)
      end function one

      !> <s| sigma.grad |sk>
      pure type(term) function sigma_grad(s, sk) result(x)
         integer, intent(in) :: s, sk
         if (s == sk) then
            x = term(real(s,dp), 0, 1, 0, 0)
         else if (s > sk) then
            x = term(1.0_dp, 0, 0, 0, 1)
         else
            x = term(1.0_dp, 0, 0, 1, 0)
         end if
      end function sigma_grad

      !> <s| i*(sigma x grad)_N |sk>, which is (sigma_minus D+ - sigma_plus D-)/2 for N=0,
      !> and (sigma_z D+- - sigma_+- d/dz)/sqrt(2) for N=+-1, with sigma_+- = sigma_x +- i*sigma_y
      pure type(term) function sigma_cross_grad(N, s, sk) result(x)
         integer, intent(in) :: N, s, sk
         x = term(0.0_dp)
         if (N == 0) then
            if (s > sk) x = term(-1.0_dp, 0, 0, 0, 1)
            if (s < sk) x = term(+1.0_dp, 0, 0, 1, 0)
         else if (s == sk) then
            x = term(s/cr2, 0, 0, merge(1,0,N==1), merge(1,0,N==-1))
         else if (s - sk == 2*N) then
            x = term(-cr2, 0, 1, 0, 0)
         end if
      end function sigma_cross_grad

      !> Spherical component N of the gradient
      pure type(term) function grad_k(N) result(x)
         integer, intent(in) :: N
         select case (N)
            case (0);     x = term(1.0_dp, 0, 1, 0, 0)
            case (1);     x = term(-1.0_dp/cr2, 0, 0, 1, 0)
            case default; x = term(+1.0_dp/cr2, 0, 0, 0, 1)
         end select
      end function grad_k

      pure type(term) function product(c, x, y) result(z)
         real(dp), intent(in) :: c
         type(term), intent(in) :: x, y
         z = term(c*x%c*y%c, x%e+y%e, x%p+y%p, x%a+y%a, x%b+y%b)
      end function product

      subroutine add_term(x, iso, part, v, r)
         type(term), intent(in) :: x
         integer, intent(in), optional :: iso, part, v, r
         if (x%c == 0.0_dp) return
         nt = nt + 1
         t(nt) = x
         if (present(iso)) t(nt)%iso = iso
         if (present(v)) t(nt)%v = v
         if (present(r)) t(nt)%r = r
         if (present(part)) t(nt)%part = part
         if (label(1:2) == 'RS') t(nt)%part = v
      end subroutine add_term

   end subroutine spin_terms

   !---------------------------------------------------------------------------
   !> The same as spin_terms for the contact term, cd*i*(sigma1 x sigma2)_K*(tau1 x tau2)_-/i*G
   !---------------------------------------------------------------------------
   subroutine contact_terms(label, K, cd, s1, s1k, s2, s2k, nt, t)
      implicit none
      character(len=*), intent(in) :: label
      integer, intent(in) :: K, s1, s1k, s2, s2k
      real(dp), intent(in) :: cd
      integer, intent(out) :: nt
      type(term), intent(out) :: t(max_terms)
      integer  :: J, m, v
      real(dp) :: c

      nt = 0
      select case (label)
         case ('GT')
            c = cd*sigma_cross_sigma(K)
            if (c == 0.0_dp) return
            nt = 1
            t(1) = term(c, part=4)
         case ('RS0','RS1','RS2','RS0I','RS1I')
            ! sqrt(3)*sum_m <1m 1K-m|JK> (r1+r2)_m/2 GT_{K-m}, see spin_terms
            read(label(3:3),*) J
            do m=-1,1
               c = 0.5_dp*cd*clebsch11(J, m, K-m)
               if (c == 0.0_dp) cycle
               c = c*sigma_cross_sigma(K-m)
               if (m /= 0) c = -m*c/cr2
               if (c == 0.0_dp) cycle
               do v=1,2
                  nt = nt + 1
                  t(nt) = term(c, v=v, r=m, part=v)
               end do
            end do
      end select

   contains

      !> <s1 s2| i*(sigma1 x sigma2)_N |s1k s2k>
      pure real(dp) function sigma_cross_sigma(N) result(x)
         integer, intent(in) :: N
         x = 0
         if (N == 0) then
            if (s1 < s1k .and. s2 > s2k) x = 2
            if (s1 > s1k .and. s2 < s2k) x = -2
         else
            if (s1 == s1k .and. s2-s2k == 2*N) x = s1*cr2
            if (s2 == s2k .and. s1-s1k == 2*N) x = -s2*cr2
         end if
      end function sigma_cross_sigma

   end subroutine contact_terms

   !---------------------------------------------------------------------------
   !> sqrt(n!/m!) * y^((m-n)/2) * exp(-y/2) * L_n^(m-n)(y) for m>=n, symmetric in m and n.
   !> Up to a phase, these are the matrix elements of exp(ikx) between oscillator functions.
   !---------------------------------------------------------------------------
   subroutine laguerre_functions(nmax, y, ell)
      implicit none
      integer,  intent(in)  :: nmax
      real(dp), intent(in)  :: y
      real(dp), intent(out) :: ell(0:nmax,0:nmax)
      integer  :: n, d
      real(dp) :: start, f0, f1, f2
      start = exp(-0.5_dp*y)
      do d=0,nmax
         if (d > 0) start = start*sqrt(y/d)
         f0 = 0; f1 = start
         do n=0,nmax-d
            ell(n+d,n) = f1
            ell(n,n+d) = f1
            f2 = ((2*n+1+d-y)*f1 - sqrt(real(n,dp)*(n+d))*f0)/sqrt(real(n+1,dp)*(n+1+d))
            f0 = f1; f1 = f2
         end do
      end do
   end subroutine laguerre_functions

   !---------------------------------------------------------------------------
   !> Points x and weights w (multiplied by exp(x^2)) of the Gauss-Hermite quadrature
   !---------------------------------------------------------------------------
   subroutine gauss_hermite(n, x, w)
      implicit none
      integer,  intent(in)  :: n
      real(dp), intent(out) :: x(n), w(n)
      integer  :: i, k, info
      real(dp) :: e(n), z(1,1), work(1), f0, f1, f2, s
      x = 0
      e = (/(sqrt(0.5_dp*i), i=1,n)/)
      call dstev('n', n, x, e, z, 1, work, info)
      if (info /= 0) stop 'gauss_hermite: dstev failed'
      do i=1,n
         f0 = 0; f1 = exp(-0.5_dp*x(i)**2)/pi**0.25_dp; s = 0
         do k=0,n-1
            s = s + f1*f1
            f2 = sqrt(2.0_dp/(k+1))*x(i)*f1 - sqrt(real(k,dp)/(k+1))*f0
            f0 = f1; f1 = f2
         end do
         w(i) = 1.0_dp/s
      end do
   end subroutine gauss_hermite

   !---------------------------------------------------------------------------
   !> Points x and weights w (multiplied by exp(x)) of the Gauss-Laguerre quadrature
   !---------------------------------------------------------------------------
   subroutine gauss_laguerre(n, x, w)
      implicit none
      integer,  intent(in)  :: n
      real(dp), intent(out) :: x(n), w(n)
      integer  :: i, k, info
      real(dp) :: e(n), z(1,1), work(1), f0, f1, f2, s
      x = (/(2.0_dp*i-1.0_dp, i=1,n)/)
      e = (/(real(i,dp), i=1,n)/)
      call dstev('n', n, x, e, z, 1, work, info)
      if (info /= 0) stop 'gauss_laguerre: dstev failed'
      do i=1,n
         f0 = 0; f1 = exp(-0.5_dp*x(i)); s = 0
         do k=0,n-1
            s = s + f1*f1
            f2 = ((2*k+1-x(i))*f1 - k*f0)/(k+1)
            f0 = f1; f1 = f2
         end do
         w(i) = 1.0_dp/s
      end do
   end subroutine gauss_laguerre

end module pnfam_extfield_2bc_fast
