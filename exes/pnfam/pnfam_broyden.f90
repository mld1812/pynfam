!------------------------------------------------------------------------------
!> This modules contains the variables and routines used for applying broyden's
!> method for mixing previous iteration results into the current iteration result.
!> The primary routine "broyden_method" is the same as used in hfbtho v3.00.
!>
!> @authors M.T. Mustonen and T. Shafer, UNC Chapel Hill, 2013-15
!> @authors E.M. Ney, UNC Chapel Hill, 2018-
!------------------------------------------------------------------------------
module pnfam_broyden
   use pnfam_logger
   use type_bigblockmatrix, only : bigblockmatrix
   implicit none
   integer, parameter, private :: dp = kind(1d0)
   integer, parameter, private :: pr = kind(1d0)
   integer, parameter, private :: ipr = kind(1)

   character(1) :: qrpa_bbroyden='N'
   integer(ipr) :: broyden_history_size, nbroy
   real(pr)     :: si
   real(pr)     :: qrpa_alphamix = 0.7

   real(dp), allocatable, target :: qrpa_broin(:), qrpa_broout(:)

   ! The Broyden vectors only hold 2QP pairs where both QPs are below the pairing cutoff.
   ! U and V are zero for all other QPs, so their amplitudes are identically zero.
   ! Components are stored in the order: reX, reY, imX, imY, (reP, reQ, imP, imQ)
   integer :: bro_ncomp = 0                 ! Number of components (4, or 8 if P and Q are active)
   integer :: bro_nxy = 0                   ! Number of elements per component without truncation
   integer :: bro_start(9) = 0              ! Component k is stored in bro_start(k)+1:bro_start(k+1)
   integer, allocatable, private :: bro_map(:) ! Index in blockmatrix%elem for each Broyden element

contains

   !---------------------------------------------------------------------------
   ! Allocate the Broyden vectors and find which matrix elements they hold.
   ! dRqp must have its block structure set. active_r and active_c indicate which
   ! QPs are below the pairing cutoff, for the row and column particle species.
   !---------------------------------------------------------------------------
   subroutine init_broyden(dRqp, active_r, active_c)
      implicit none
      type(bigblockmatrix), intent(in) :: dRqp
      logical, intent(in) :: active_r(:), active_c(:)
      integer :: n

      bro_nxy = size(dRqp%m12%elem)
      bro_ncomp = 4
      if (allocated(dRqp%m11%elem)) bro_ncomp = 8

      if (allocated(bro_map)) deallocate(bro_map)
      allocate(bro_map(bro_ncomp*bro_nxy))
      bro_start = 0
      n = 0
      call add_component(1, dRqp%m12)
      call add_component(2, dRqp%m21)
      call add_component(3, dRqp%m12)
      call add_component(4, dRqp%m21)
      if (bro_ncomp == 8) then
         call add_component(5, dRqp%m11)
         call add_component(6, dRqp%m22)
         call add_component(7, dRqp%m11)
         call add_component(8, dRqp%m22)
      end if
      bro_map = bro_map(1:n)
      nbroy = n

      if (allocated(qrpa_broin)) deallocate(qrpa_broin, qrpa_broout)
      allocate(qrpa_broin(nbroy), qrpa_broout(nbroy))
      qrpa_broin = 0; qrpa_broout = 0

   contains

      subroutine add_component(k, mat)
         use type_blockmatrix, only : blockmatrix, nb, db, isstart
         implicit none
         integer, intent(in) :: k
         type(blockmatrix), intent(in) :: mat
         integer :: ibr, ibc, i1, i2, ipt

         ipt = 0
         do ibr=1, nb
            ibc = mat%ir2c(ibr)
            if (ibc == 0) cycle
            do i2=isstart(ibc), isstart(ibc)+db(ibc)-1 ! column
               do i1=isstart(ibr), isstart(ibr)+db(ibr)-1 ! row
                  ipt = ipt + 1
                  if (active_r(i1) .and. active_c(i2)) then
                     n = n + 1
                     bro_map(n) = ipt
                  end if
               end do
            end do
         end do
         bro_start(k+1) = n
      end subroutine add_component

   end subroutine init_broyden

   ! Copy component k from a matrix to a Broyden vector
   subroutine gather(k, elem, vec)
      implicit none
      integer, intent(in) :: k
      real(dp), intent(in) :: elem(:)
      real(dp), intent(inout) :: vec(:)
      integer :: i
      do i=bro_start(k)+1, bro_start(k+1)
         vec(i) = elem(bro_map(i))
      end do
   end subroutine gather

   ! Copy component k from a Broyden vector to a matrix (elements not stored are zero)
   subroutine scatter(k, vec, elem)
      implicit none
      integer, intent(in) :: k
      real(dp), intent(in) :: vec(:)
      real(dp), intent(inout) :: elem(:)
      integer :: i
      elem = 0
      do i=bro_start(k)+1, bro_start(k+1)
         elem(bro_map(i)) = vec(i)
      end do
   end subroutine scatter

   ! Convert X and Y to/from a complex vector with bro_start(3) elements, again
   ! without the amplitudes that are zero due to the pairing cutoff (for GMRES)
   subroutine gather_complex_xy(re, im, vec)
      implicit none
      type(bigblockmatrix), intent(in) :: re, im
      complex(dp), intent(out) :: vec(:)
      integer :: i
      do i=1, bro_start(2)
         vec(i) = dcmplx(re%m12%elem(bro_map(i)), im%m12%elem(bro_map(i)))
      end do
      do i=bro_start(2)+1, bro_start(3)
         vec(i) = dcmplx(re%m21%elem(bro_map(i)), im%m21%elem(bro_map(i)))
      end do
   end subroutine gather_complex_xy

   subroutine scatter_complex_xy(vec, re, im)
      implicit none
      complex(dp), intent(in) :: vec(:)
      type(bigblockmatrix), intent(inout) :: re, im
      integer :: i
      re%m12%elem = 0; re%m21%elem = 0
      im%m12%elem = 0; im%m21%elem = 0
      do i=1, bro_start(2)
         re%m12%elem(bro_map(i)) = dble(vec(i))
         im%m12%elem(bro_map(i)) = dimag(vec(i))
      end do
      do i=bro_start(2)+1, bro_start(3)
         re%m21%elem(bro_map(i)) = dble(vec(i))
         im%m21%elem(bro_map(i)) = dimag(vec(i))
      end do
   end subroutine scatter_complex_xy

   ! Convert qrpa_broin to/from an array with all bro_ncomp*bro_nxy elements (for storage on disk)
   subroutine get_full_broin(full)
      implicit none
      real(dp), intent(out) :: full(:)
      integer :: k
      do k=1, bro_ncomp
         call scatter(k, qrpa_broin, full((k-1)*bro_nxy+1:k*bro_nxy))
      end do
   end subroutine get_full_broin

   subroutine set_full_broin(full)
      implicit none
      real(dp), intent(in) :: full(:)
      integer :: k
      do k=1, bro_ncomp
         call gather(k, full((k-1)*bro_nxy+1:k*bro_nxy), qrpa_broin)
      end do
   end subroutine set_full_broin

   subroutine set_broinout_from_dRqp(dRqp_re, dRqp_im, io)
      implicit none
      type(bigblockmatrix), intent(in) :: dRqp_re, dRqp_im
      character(1), intent(in) :: io
      real(dp), pointer :: qrpa_bro(:)

      nullify(qrpa_bro)
      select case(io)
         case('i')
            qrpa_bro => qrpa_broin
         case('o')
            qrpa_bro => qrpa_broout
      end select

      ! Make sure sizes match up
      if (size(dRqp_re%m12%elem) /= bro_nxy) call abort
      if (allocated(dRqp_re%m11%elem) .neqv. (bro_ncomp == 8)) call abort

      call gather(1, dRqp_re%m12%elem, qrpa_bro) !rex
      call gather(2, dRqp_re%m21%elem, qrpa_bro) !rey
      call gather(3, dRqp_im%m12%elem, qrpa_bro) !imx
      call gather(4, dRqp_im%m21%elem, qrpa_bro) !imy

      if (bro_ncomp == 8) then
         call gather(5, dRqp_re%m11%elem, qrpa_bro) !rep
         call gather(6, dRqp_re%m22%elem, qrpa_bro) !req
         call gather(7, dRqp_im%m11%elem, qrpa_bro) !imp
         call gather(8, dRqp_im%m22%elem, qrpa_bro) !imq
      end if

   end subroutine

   subroutine set_dRqp_from_broin(dRqp_re, dRqp_im)
      implicit none
      type(bigblockmatrix), intent(inout) :: dRqp_re, dRqp_im

      ! Make sure sizes match up
      if (size(dRqp_re%m12%elem) /= bro_nxy) call abort
      if (allocated(dRqp_re%m11%elem) .neqv. (bro_ncomp == 8)) call abort

      call scatter(1, qrpa_broin, dRqp_re%m12%elem) !rex
      call scatter(2, qrpa_broin, dRqp_re%m21%elem) !rey
      call scatter(3, qrpa_broin, dRqp_im%m12%elem) !imx
      call scatter(4, qrpa_broin, dRqp_im%m21%elem) !imy

      if (bro_ncomp == 8) then
         call scatter(5, qrpa_broin, dRqp_re%m11%elem) !rep
         call scatter(6, qrpa_broin, dRqp_re%m22%elem) !req
         call scatter(7, qrpa_broin, dRqp_im%m11%elem) !imp
         call scatter(8, qrpa_broin, dRqp_im%m22%elem) !imq
      end if

   end subroutine

   !---------------------------------------------------------------------------
   ! A wrapper for the more general modified Broyden mixing routine
   !---------------------------------------------------------------------------
   subroutine qrpa_broyden(niter, dRqp_re, dRqp_im)!nuv, x1, x2, x3, x4, x5, x6, x7, x8)
      implicit none
      integer, intent(in)  :: niter
      type(bigblockmatrix), intent(inout) :: dRqp_re, dRqp_im

      ! The Broyden mixing routine operates on a real array; Therefore we need
      ! to unpack the complex values to a real array, call the Broyden routine,
      ! and then repack the real and imaginary parts to the complex arrays
      call set_broinout_from_dRqp(dRqp_re,dRqp_im,'o')

      call broyden_method(nbroy,qrpa_broout,qrpa_broin,qrpa_alphamix,si,niter,&
          broyden_history_size,qrpa_bbroyden)

      call set_dRqp_from_broin(dRqp_re,dRqp_im)

   end subroutine qrpa_broyden

  !======================================================================================
  ! The following routine has been copy/pasted from HFBTHO v2.00d
  ! Stoitsov et al., Comp. Phys. Comm. 184 (2013) 1592
  !======================================================================================
  Subroutine broyden_method(N,vout,vin,alpha,si,iter,M,bbroyden)
    !---------------------------------------------------------------------
    ! Modified Broyden's method: D.D.Johnson, PRB 38, 12807 (1988)
    ! Adopted from: (C) 2001 PWSCF group
    ! Input :
    !  N      dimension of arrays vin,vout
    !  vin    outpu at previous iteration
    !  vout   output at current iteration
    !  alpha  mixing factor (0 < alpha <= 1)
    !  iter   current iteration number
    !  M      number of iterations in Broyden history
    !         (M=0 Linear mixing)
    ! Output:
    !  si     MaxVal(Abs(vout-vin))
    !  vin    Broyden/Linear mixing result
    !  vout   vout-vin
    !  bbroyden='B' Broyden mixing, curvature>0
    !  bbroyden='L' Linear mixing,  curvature<0
    !---------------------------------------------------------------------
    Implicit None
    Integer(ipr),    Intent(In)     :: N,iter,M
    Real(pr),        Intent(In)     :: alpha
    Real(pr),        Intent(Out)    :: si
    Character(1),    Intent(Out)    :: bbroyden
    Real(pr),        Intent(InOut)  :: vout(N),vin(N)
    Integer(ipr)                    :: iter_used,ipos,inext,info
    Integer(ipr), Allocatable,Save  :: iwork(:)
    Real(pr),    Allocatable, Save  :: beta(:,:),beta_store(:,:),work(:)
    Real(pr),    Allocatable, Save  :: df(:,:),dv(:,:),curv(:),gamma(:)
    Real(pr),    Parameter          :: w0=0.010_pr
    Real(pr)                        :: DNRM2,normi,sf
    !
    sf=-1.0_pr; Call DAXPY(N,sf,vin,1,vout,1) ! vout' = vout - vin
    si=Maxval(Abs(vout))
    !---------------------------------------------------------------------
    ! No mixing
    !---------------------------------------------------------------------
    If (M < 0) Then
       bbroyden='N'
       sf=+1.0_pr; Call DAXPY(N,sf,vout,1,vin,1) ! vin = vin + vout' = vout
       Return
    End If
    !---------------------------------------------------------------------
    ! Linear mixing
    !---------------------------------------------------------------------
    If(M.Eq.0.Or.iter.Eq.0) Then
       bbroyden='L'; Call DAXPY(N,alpha,vout,1,vin,1) ! vin = vin + alpha*vout
       Return
    End If
    !---------------------------------------------------------------------
    ! Broyden mixing
    !---------------------------------------------------------------------
    bbroyden='B'
    iter_used=Min(iter-1,M)
    ipos=iter-1-((iter-2)/M)*M
    inext=iter-((iter-1)/M)*M
    If (iter.Eq.1) Then
       If(Allocated(curv)) Deallocate(curv,df,dv,beta,beta_store,work,iwork,gamma)
       Allocate(curv(N),df(N,M),dv(N,M),beta(M,M),beta_store(M,M),work(M),iwork(M),gamma(M))
    Else
       df(:,ipos)=vout(:)-df(:,ipos)
       dv(:,ipos)= vin(:)-dv(:,ipos)
       Normi=1.0_pr/DNRM2(N,df(1,ipos),1)
       Call DSCAL(N,Normi,df(1,ipos),1)
       Call DSCAL(N,Normi,dv(1,ipos),1)
       Call DAXPY(N,alpha,df(1,ipos),1,dv(1,ipos),1) ! dv stores u = dv + alpha*df (vector u in the paper)
       ! Overlaps <df_i|df_j> are kept in beta_store (upper triangle), because DSYSV
       ! overwrites beta. Only the row/column of the new vector df(:,ipos) changes.
       Call DGEMV('T',N,iter_used,1.0_pr,df(1,1),N,df(1,ipos),1,0.0_pr,work(1),1)
       beta_store(1:ipos-1,ipos)=work(1:ipos-1)
       beta_store(ipos,ipos)=w0*w0 + 1.0_pr
       beta_store(ipos,ipos+1:iter_used)=work(ipos+1:iter_used) ! Empty until the history wraps
       beta(1:iter_used,1:iter_used)=beta_store(1:iter_used,1:iter_used)
    Endif
    curv=alpha*vout
    If (iter_used.Gt.0) Then
       Call DGEMV('T',N,iter_used,1.0_pr,df(1,1),N,vout,1,0.0_pr,gamma(1),1) ! c_i = <df_i|vout>
       Call DSYSV('U',iter_used,1,beta(1,1),M,iwork,gamma(1),M,work,M,info)  ! gamma = beta^(-1)*c
       If(info.Ne.0) call abort(' In Broyden: info at DSYSV ')
       Call DGEMV('N',N,iter_used,-1.0_pr,dv(1,1),N,gamma(1),1,1.0_pr,curv(1),1) ! curv = curv - u*gamma
    End If
    Call DCOPY(N,vout,1,df(1,inext),1)
    Call DCOPY(N,vin ,1,dv(1,inext),1)
    sf=+1.0_pr; Call DAXPY(N,sf,curv,1,vin,1) ! vin = vin + curv
  End Subroutine broyden_method

end module pnfam_broyden