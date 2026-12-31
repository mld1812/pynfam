!------------------------------------------------------------------------------
!> extfield_2bc.f90
!>
!> Compute the charge-changing external field from two-body weak currents
!> (in single particle configuration space) by contracting the two-body matrix
!> elements of the interaction with the one-body density matrices.
!>
!> E.M. Ney, UNC Chapel Hill 2020
!------------------------------------------------------------------------------
module pnfam_extfield_2bc

   integer,  parameter, private :: dp = kind(1d0), pr = kind(1d0), ipr = kind(1)

    ! 1 = Opt, 2 = Sep, 3 = Notsep, 4 = All
    ! < 0 will print matrix elements, 0 just does opt without print
   integer :: debug = 0

contains

  !> Contract Vr, Vz with the density to calculate the effective one body operator
  !> (written for beta-; for beta+ exchange p and n)
  !>
  !>    Fsp_pn = (Gamma_pn, Delta(+)_pn; -Delta(-)_pn, 0)
  !>
  !> The lower right corner is -(Gamma_np)^T, which is zero because the current only turns n into p.
  !> The current is not hermitian, so Delta(+) and Delta(-) are different:
  !>
  !>    Gamma_ac    = sum_{bd} Jbar_{ab,cd} rho_{db}            Omega_a - Omega_c =  K
  !>    Delta(+)_ac = sum_{bd} J_{ac,bd} kappa_{bd}  (b,d = n)  Omega_a + Omega_c =  K   (op%mat12)
  !>    Delta(-)_ac = sum_{bd} J_{bd,ac} kappa_{bd}  (b,d = p)  Omega_a + Omega_c = -K   (op%mat21)
  !>
  !> With kap = kmat(d,b) for b,d with Omega > 0, the pairing tensor in the pnfam basis is
  !> kappa_{b,dbar} = kap, kappa_{bbar,d} = -kap. The time-reversed basis states have an extra
  !> sign if the original spin is down, which gives the factors sd and sb below.
  subroutine effective_2bc_extfield(op)
    use type_extfield_2bc
    use type_extfield
    use type_gamdel_2bc
    use hfb_solution
    use type_blockmatrix, only : db, isstart
    use type_blockmatrix, only : allocate_blockmatrix, copy_block_structure, reorder_blockmatrix_basis
    use pnfam_logger

    implicit none

    type(external_field), intent(inout) :: op

    ! Common variables
    integer(ipr) :: ra,rb,rc,rd !> r quantum numbers
    integer(ipr) :: la,lb,lc,ld !> l quantum numbers
    integer(ipr) :: za,zb,zc,zd !> z quantum numbers
    integer(ipr) :: sa,sb,sc,sd !> s quantum numbers
    integer(ipr) :: sdb !> Total spin times 2
    integer :: ita,itb,itc,itd !> State index
    integer :: iba,ibb,ibc,ibd !> block number
    integer :: ida,idb,idc,idd !> Number of states in block
    integer :: isa,isb,isc,isd !> Index of 1st state in block ib, overall
    integer :: ina,inb,inc,ind !> Index of state, within the block
    integer :: nac, ndb !> Column major index within a block
    integer :: img !> Index in vectorized array for 1st element of block
    ! Handle TR states
    integer :: ita_tr,itc_tr
    integer :: a_tr,c_tr, sign_a, sign_c, sign_db
    ! Separable loop variables
    integer :: nzac, npb, npd, nld, nlb, izb, izd, ob, jd, jb, ibbx
    ! (Each thread has a copy. The optimized version only uses nY0 gaussians, and needs Zkap only
    !  for the pairing field. The debug versions use the full size.)
    type(extfield_2bc) :: Zrho_n_dir(1:merge(nY0,nspatial,debug==0),0:nrx,0:nrx,0:1,0:1,1:nox+1)
    type(extfield_2bc) :: Zrho_p_dir(1:merge(nY0,nspatial,debug==0),0:nrx,0:nrx,0:1,0:1,1:nox+1)
    type(extfield_2bc) :: Zrho_n_exc(1:merge(nY0,nspatial,debug==0),0:nrx,0:nrx,0:1,0:1,1:nox+1)
    type(extfield_2bc) :: Zrho_p_exc(1:merge(nY0,nspatial,debug==0),0:nrx,0:nrx,0:1,0:1,1:nox+1)
    type(extfield_2bc) :: Zkap_p(1:merge(nY0,nspatial,debug==0),0:nrx,0:nrx,0:1,0:1,&
                                 1:merge(0,nox+1,debug==0 .and. op%use_2bc(3)==1)) !> For Delta(+)
    type(extfield_2bc) :: Zkap_m(1:merge(nY0,nspatial,debug==0),0:nrx,0:nrx,0:1,0:1,&
                                 1:merge(0,nox+1,debug==0 .and. op%use_2bc(3)==1)) !> For Delta(-)
    type(extfield_2bc) :: zrho_nd
    type(extfield_2bc) :: zrho_pd
    type(extfield_2bc) :: zrho_ne
    type(extfield_2bc) :: zrho_pe
    type(extfield_2bc) :: zkap
    type(extfield_2bc) :: zero_2bc
    ! Special pnfam treatment
    type(extfield_2bc) :: Jz_dir, Jz_exc, Jz_del, Jr_dir, Jr_exc, Jr_del
    logical  :: gblock, pblock, mblock !> non-zero blocks of Gamma, Delta(+), Delta(-)
    real(dp) :: rho_p, rho_n, kap_p, kap_m !> kap_p/kap_m: kappa used for Delta(+)/Delta(-)
    real(dp), dimension(6) :: gam, delp, delm
    real(dp) :: gam1
    type(gamdel_2bc) :: gam_field, delp_field, delm_field
    integer  :: g, i, nxy
    logical  :: bminus, use_del
    ! OpenMP
    integer :: ng, op_k, op_nb
    real(dp), allocatable, dimension(:) :: op_elem, op12_elem, op21_elem
    integer, allocatable, dimension(:) :: op_ir2c, op_ir2m, op12_ir2c, op12_ir2m, op21_ir2c, op21_ir2m

    ! Desired future behavior for use_2bc:
    ! * I don't want to change operator names anywhere, since 2BC should
    !   just be corrections to 1BC and so should be handled identically
    !   (as far as python is concerned). The treatment of 2BC is entirely
    !   determined by use_2bc value to adjust the extfield upfront.
    ! * 1st digit:
    !      1 = Full FAM, 2 = SNM+LDA, 3 = ASNM+LDA
    ! * 2nd digit:
    !      1 = 1+2Body, 2 = 2Body only
    ! * 3rd digit:
    !      1 = Gamma only, 2 = Delta only, 3 = Gamma+Delta
    !      (Gamma is always calculated here, so that the .tbc file is complete.
    !       For 2 = Delta only it is left out in setup_extfield)
    ! * 0 = 1Body only
    bminus = op%beta_minus
    use_del = op%use_2bc(3) /= 1

    ! Additional blockmatrices for the pairing fields
    nxy = size(op%mat%elem)
    if (use_del) then
       op%mat12%elem = 0
       op%mat21%elem = 0
       call allocate_gamdel(op%del12, nxy)  ; call zero_gamdel(op%del12)
       call allocate_gamdel(op%del21, nxy)  ; call zero_gamdel(op%del21)
       call allocate_gamdel(delp_field, nxy); call zero_gamdel(delp_field)
       call allocate_gamdel(delm_field, nxy); call zero_gamdel(delm_field)
    end if
    op%mat%elem = 0
    call allocate_gamdel(op%gam, nxy)
    call zero_gamdel(op%gam)
    call allocate_gamdel(gam_field, nxy)
    call zero_gamdel(gam_field)

    ! Populate the arrays needed for calculating Gaussian matrix elements
    call init_extfield_2bc_type(.true.)

    call zero_extfield_2bc(Jz_dir); call zero_extfield_2bc(Jr_dir)
    call zero_extfield_2bc(Jz_exc); call zero_extfield_2bc(Jr_exc)
    call zero_extfield_2bc(Jz_del); call zero_extfield_2bc(Jr_del)
    call zero_extfield_2bc(zero_2bc)
    Jz_dir%k = op%k ; Jr_dir%k = op%k
    Jz_exc%k = op%k ; Jr_exc%k = op%k
    Jz_del%k = op%k ; Jr_del%k = op%k
    zero_2bc%k = op%k

    if (abs(debug)<=1.or.abs(debug)==4) then

       ! All couplings are zero, nothing to do
       if (abs(c4) < 1e-10 .and. abs(c3) < 1e-10 .and. .not. use_p) return

       ! OMP has trouble with allocatable derived types, let's avoid it
       op_nb = size(op%mat%ir2c)

       if (allocated(op_ir2c)) deallocate(op_ir2c, op_ir2m, op_elem)
       allocate(op_ir2c(op_nb), op_ir2m(op_nb), op_elem(nxy))
       op_elem = 0
       op_ir2c = op%mat%ir2c
       op_ir2m = op%mat%ir2m
       op_k = op%k
       ng = nY0
       if (allocated(op12_ir2c)) deallocate(op12_ir2c, op12_ir2m, op12_elem, op21_ir2c, op21_ir2m, op21_elem)
       allocate(op12_ir2c(op_nb), op12_ir2m(op_nb), op21_ir2c(op_nb), op21_ir2m(op_nb))
       allocate(op12_elem(merge(nxy,0,use_del)), op21_elem(merge(nxy,0,use_del)))
       op12_ir2c = 0; op12_ir2m = 0; op12_elem = 0
       op21_ir2c = 0; op21_ir2m = 0; op21_elem = 0
       if (use_del) then
          op12_ir2c = op%mat12%ir2c; op12_ir2m = op%mat12%ir2m
          op21_ir2c = op%mat21%ir2c; op21_ir2m = op%mat21%ir2m
       end if

       ! Tabulate the radial matrix elements, which don't depend on the z quantum numbers or spins
       call build_radial_table(op_k, nrlx, use_p)

!$OMP Parallel Default(NONE)&
!$OMP& SHARED(nzx, zero_2bc, nbx, bminus,&
!$OMP&        nttx, noo, nrr, nll, nss,&
!$OMP&        nzzx, nzz, ib_zrls, i_zrls, db, isstart,&
!$OMP&        rmat, kmat,&
!$OMP&        ng, use_del,&
!$OMP&        ntx, hnz, hnr, hnl, hns, ib_itx,&
!$OMP&        op_ir2c, nox, nrx, nrlx,&
!$OMP&        op_k, op_ir2m, op_elem, gam_field,&
!$OMP&        op12_ir2c, op12_ir2m, op12_elem, delp_field,&
!$OMP&        op21_ir2c, op21_ir2m, op21_elem, delm_field)&
! Privates are declared, uninitialized on each individual thread
!$OMP& PRIVATE(nzac,&
!$OMP&         Zrho_n_dir, Zrho_p_dir, Zrho_n_exc, Zrho_p_exc, Zkap_p, Zkap_m,&
!$OMP&         zc, za,&
!$OMP&         itb, npb, rb, lb, sb, nlb,&
!$OMP&         itd, npd, rd, ld, sd, nld,&
!$OMP&         izb, zb, ibb, jb, idb, isb, ibbx, inb,&
!$OMP&         izd, zd, ibd, jd,      isd,       ind,&
!$OMP&         ndb, rho_n, rho_p, kap_p, kap_m,&
!$OMP&         g, Jz_dir, Jz_exc, Jz_del,&
!$OMP&         ita_tr, ita, a_tr, ra, la, sa, iba, ida, isa, ina, sign_a,&
!$OMP&         itc_tr, itc, c_tr, rc, lc, sc, ibc, idc, isc, inc, sign_c,&
!$OMP&         gblock, pblock, mblock, gam, delp, delm,&
!$OMP&         ob, sdb, sign_db,&
!$OMP&         zrho_nd, zrho_pd, zrho_ne, zrho_pe, zkap,&
!$OMP&         Jr_dir, Jr_exc, Jr_del,&
!$OMP&         nac, img)

       ! Re-initialized K on each thread
       Jz_dir%k = op_k ; Jr_dir%k = op_k
       Jz_exc%k = op_k ; Jr_exc%k = op_k
       Jz_del%k = op_k ; Jr_del%k = op_k

!$OMP DO SCHEDULE(DYNAMIC)
       ! Loop over za and zc using a single loop, knowing z in [0,nzx]
       ! This ensures the density used in the z contractions matches the one used in the r contraction
       do nzac = 1,(nzx+1)**2
          ! Initialize arrays to have zeroed 2bc types
          Zrho_n_dir = zero_2bc
          Zrho_p_dir = zero_2bc
          Zrho_n_exc = zero_2bc
          Zrho_p_exc = zero_2bc
          Zkap_p = zero_2bc
          Zkap_m = zero_2bc

          ! zc cycles [0,nzx] then za increases by 1, repeat
          zc = mod(nzac-1,nzx+1)   ! Equivalent to: do za=0,nzx
          za = (nzac-zc-1)/(nzx+1) !                   do zc=0,nzx

          ! Loop over (d,b) states with a given (k,r,l,s) < ntx
          do itb = 1,nttx
             npb = noo(itb) ! k = Omega+1/2
             rb = nrr(itb); lb = nll(itb); sb = nss(itb)
             nlb = mod(npb-lb+1,2) ! There are only 2 values of l that give an Omega, l = Omega +/- 1/2
             do itd = 1,nttx
                npd = noo(itd)

                if(npb.ne.npd) cycle ! check kb=kd

                rd = nrr(itd); ld = nll(itd); sd = nss(itd)
                nld = mod(npd-ld+1,2)

                ! Loop over (d,b) states with a given (z,par) for states with a given (k,r,l,s)
                ! nzzx = number of such (z,par) states for i_krls, nzz = nzz(n_krls, n_zpar)
                do izb = 1,nzzx(itb)
                   zb  = nzz(itb,izb)
                   ibb = ib_zrls(zb,rb,lb,(sb+1)/2) ! get standard block from combo of QNs
                   jb  = i_zrls(zb,rb,lb,(sb+1)/2) ! get standard state index from combo of QNs
                   idb = db(ibb)
                   isb = isstart(ibb)-1
                   ibbx= ibb + nbx
                   inb = jb - isb

                   do izd = 1,nzzx(itd)
                      zd  = nzz(itd,izd)
                      ibd = ib_zrls(zd,rd,ld,(sd+1)/2)

                      if(ibb.ne.ibd) cycle ! We checked kb=kd, this checks (kb,parb)=(kd,pard) (for rho AND kap)
                      jd  = i_zrls(zd,rd,ld,(sd+1)/2)
                      isd = isstart(ibd)-1
                      ind = jd - isd

                      ndb = ind + (inb-1)*idb ! Vectorized index within block
                      rho_n = rmat(ndb,ibb)*0.5_dp! rho_db
                      rho_p = rmat(ndb,ibbx)*0.5_dp
                      kap_p = kmat(ndb,merge(ibb,ibbx,bminus)) ! kappa_{b \bar{d}}: n for beta-, p for beta+
                      kap_m = kmat(ndb,merge(ibbx,ibb,bminus)) !                    p for beta-, n for beta+

                      ! Loop over gaussians and contract over z, populate Z_db(r,l,k)
                      do g = 1, ng
                         call calc_Jz_opt(Jz_dir,g,za,zb,zc,zd)
                         if (zc == zd) then
                            Jz_exc = Jz_dir
                         else
                            call calc_Jz_opt(Jz_exc,g,za,zb,zd,zc)
                         end if
                         call add_extfield_2bc(Zrho_n_dir(g,rd,rb,nld,nlb,npb),&
                            scalar_mult_extfield_2bc(Jz_dir, rho_n))
                         call add_extfield_2bc(Zrho_p_dir(g,rd,rb,nld,nlb,npb),&
                            scalar_mult_extfield_2bc(Jz_dir, rho_p))

                         call add_extfield_2bc(Zrho_n_exc(g,rd,rb,nld,nlb,npb),&
                            scalar_mult_extfield_2bc(Jz_exc, rho_n))
                         call add_extfield_2bc(Zrho_p_exc(g,rd,rb,nld,nlb,npb),&
                            scalar_mult_extfield_2bc(Jz_exc, rho_p))
                         if (use_del) then
                            call calc_Jz_opt(Jz_del,g,za,zc,zb,zd)
                            call add_extfield_2bc(Zkap_p(g,rd,rb,nld,nlb,npb),&
                               scalar_mult_extfield_2bc(Jz_del, kap_p))
                            call calc_Jz_opt(Jz_del,g,zb,zd,za,zc)
                            call add_extfield_2bc(Zkap_m(g,rd,rb,nld,nlb,npb),&
                               scalar_mult_extfield_2bc(Jz_del, kap_m))
                         end if
                      enddo !ig
                   enddo ! izd
                enddo !izb
             enddo !itd
          enddo !itb

          ! Loop over ALL states (a,c) to populate Gamma_ac (including TR states)
          do ita_tr = 1,ntx*2
             ! Allow us to use the original HFBTHO quantities without explicit TR states
             if (ita_tr > ntx) then
                ita = ita_tr - ntx
                a_tr = -1
             else
                ita = ita_tr
                a_tr = 1
             end if
             if(za.ne.hnz(ita)) cycle
             ! From HFBTHO (no TR states)
             ra = hnr(ita); la = hnl(ita); sa = hns(ita)
             ! Adjust for TR states
             sa = sa*a_tr; la = la*a_tr
             ! From PNFAM (TR states included)
             iba = ib_itx(ita_tr)
             ida = db(iba)
             isa = isstart(iba)-1
             ina = ita_tr-isa
             ! Sign change from spin<0 TR WFs
             sign_a = 1
             if (ita_tr > ntx .and. hns(ita) < 0) sign_a = -1

             do itc_tr = 1,ntx*2
                if (itc_tr > ntx) then
                   itc = itc_tr - ntx
                   c_tr = -1
                else
                   itc = itc_tr
                   c_tr = 1
                end if
                if(zc.ne.hnz(itc)) cycle
                ! From HFBTHO (no TR states)
                rc = hnr(itc); lc = hnl(itc); sc = hns(itc)
                ! Adjust for TR states
                sc = sc*c_tr; lc = lc*c_tr
                ! From PNFAM (TR states included)
                ibc = ib_itx(itc_tr)
                idc = db(ibc)
                isc = isstart(ibc)-1
                inc = itc_tr-isc

                ! Are we in a non-zero block?
                gblock = (op_ir2c(iba) == ibc)
                pblock = use_del .and. (op12_ir2c(iba) == ibc)
                mblock = use_del .and. (op21_ir2c(iba) == ibc)
                if (.not.(gblock .or. pblock .or. mblock)) cycle

                sign_c = 1
                if (itc_tr > ntx .and. hns(itc) < 0) sign_c = -1

                gam = 0.0_dp
                delp = 0.0_dp
                delm = 0.0_dp

                ! Loop over (d,b) states (k,l,r,s) for the contraction over r.
                ! There are only 2 ls that give a K, loop over K and 2 ls, which fixes s
                do ob = 0,nox ! nox = max(k-1) = max(Omega - 1/2)
                   ibb = ob + 1 ! This should match npb=k=Omega+1/2, ob=k-1=Omega-1/2
                   do nlb = 0,1
                      lb = ob+nlb
                      sb = -2*nlb+1
                      do nld = 0,1
                         ld = ob+nld

                         ! Currents change nl by K,K+1,K-1 only
                         ! This is already taken care of by block structure??
                         ! This condition is never true in trials...
                         !if(la+lb-lc-ld /= op%k+1 .and.&
                         !   la+lb-lc-ld /= op%k   .and.&
                         !   la+lb-lc-ld /= op%k-1 .and.&
                         !   la-lb-lc+ld /= op%k+1 .and.&
                         !   la-lb-lc+ld /= op%k   .and.&
                         !   la-lb-lc+ld /= op%k-1) then
                         !   cycle
                         !end if

                         sd = -2*nld+1
                         sdb = sd + sb

                         sign_db = 1
                         if (sdb == 0) sign_db = -1

                         do rb = 0,nrx
                            if(2*rb+lb.gt.nrlx) cycle ! Make sure the QNs in the loop match with HO states
                            do rd = 0,nrx
                               if(2*rd+ld.gt.nrlx) cycle

                               ! Loop over gaussians and finish the contraction over (r,l)
                               do g = 1,ng
                                  if (gblock) then
                                     ! Non TR states
                                     if(la+lb-lc-ld == op_k+1 .or.&
                                        la+lb-lc-ld == op_k   .or.&
                                        la+lb-lc-ld == op_k-1) then
                                        zrho_nd = Zrho_n_dir(g,rd,rb,nld,nlb,ibb)
                                        zrho_pd = Zrho_p_dir(g,rd,rb,nld,nlb,ibb)
                                        zrho_ne = Zrho_n_exc(g,rd,rb,nld,nlb,ibb)
                                        zrho_pe = Zrho_p_exc(g,rd,rb,nld,nlb,ibb)
                                        call calc_Jr_opt(Jr_dir,g,ra,la, rb, lb, rc,lc, rd, ld)
                                        if (rc==rd .and. lc==ld) then
                                           Jr_exc = Jr_dir
                                        else
                                           call calc_Jr_opt(Jr_exc,g,ra,la, rb, lb, rd,ld, rc, lc)
                                        end if
                                        call multiply_extfield_2bc(zrho_nd, Jr_dir)
                                        call multiply_extfield_2bc(zrho_pd, Jr_dir)
                                        call multiply_extfield_2bc(zrho_ne, Jr_exc)
                                        call multiply_extfield_2bc(zrho_pe, Jr_exc)
                                        gam = gam + calc_gam_sep(zrho_nd,zrho_pd,zrho_ne,zrho_pe,sa,sc,sd,sb,bminus)
                                     end if

                                     ! TR states for (d,b) NOTE: (a,c) TR states ARE looped over, (d,b) are NOT
                                     if(la-lb-lc+ld == op_k+1 .or.&
                                        la-lb-lc+ld == op_k   .or.&
                                        la-lb-lc+ld == op_k-1) then
                                        zrho_nd = Zrho_n_dir(g,rd,rb,nld,nlb,ibb)
                                        zrho_pd = Zrho_p_dir(g,rd,rb,nld,nlb,ibb)
                                        zrho_ne = Zrho_n_exc(g,rd,rb,nld,nlb,ibb)
                                        zrho_pe = Zrho_p_exc(g,rd,rb,nld,nlb,ibb)
                                        if ((lb/=0 .or. ld/=0) .or. (la+lb-lc-ld /= op_k+1 .and.&
                                                                     la+lb-lc-ld /= op_k   .and.&
                                                                     la+lb-lc-ld /= op_k+1)) then
                                           call calc_Jr_opt(Jr_dir,g,ra, la, rb,-lb, rc, lc, rd,-ld)
                                        end if
                                        if (rc==rd .and. lc==-ld) then
                                           Jr_exc = Jr_dir
                                        else
                                           call calc_Jr_opt(Jr_exc,g,ra, la, rb,-lb, rd,-ld, rc, lc)
                                        end if
                                        call multiply_extfield_2bc(zrho_nd, Jr_dir)
                                        call multiply_extfield_2bc(zrho_pd, Jr_dir)
                                        call multiply_extfield_2bc(zrho_ne, Jr_exc)
                                        call multiply_extfield_2bc(zrho_pe, Jr_exc)
                                        gam = gam + sign_db*calc_gam_sep(zrho_nd,zrho_pd,zrho_ne,zrho_pe,sa,sc,-sd,-sb,bminus)
                                     end if
                                  end if
                                  if (pblock) then
                                     ! kappa_{b,dbar}
                                     if (abs(la+lc-lb+ld-op_k) <= 1) then
                                        zkap = Zkap_p(g,rd,rb,nld,nlb,ibb)
                                        call calc_Jr_opt(Jr_del,g,ra,la, rc,lc, rb,lb, rd,-ld)
                                        call multiply_extfield_2bc(zkap, Jr_del)
                                        delp = delp + sd*calc_delp_sep(zkap,sa,sc,sb,-sd)
                                     end if
                                     ! kappa_{bbar,d}
                                     if (abs(la+lc+lb-ld-op_k) <= 1) then
                                        zkap = Zkap_p(g,rd,rb,nld,nlb,ibb)
                                        call calc_Jr_opt(Jr_del,g,ra,la, rc,lc, rb,-lb, rd,ld)
                                        call multiply_extfield_2bc(zkap, Jr_del)
                                        delp = delp - sb*calc_delp_sep(zkap,sa,sc,-sb,sd)
                                     end if
                                  end if
                                  if (mblock) then
                                     ! kappa_{b,dbar}
                                     if (abs(lb-ld-la-lc-op_k) <= 1) then
                                        zkap = Zkap_m(g,rd,rb,nld,nlb,ibb)
                                        call calc_Jr_opt(Jr_del,g,rb,lb, rd,-ld, ra,la, rc,lc)
                                        call multiply_extfield_2bc(zkap, Jr_del)
                                        delm = delm + sd*calc_delm_sep(zkap,sa,sc,sb,-sd)
                                     end if
                                     ! kappa_{bbar,d}
                                     if (abs(-lb+ld-la-lc-op_k) <= 1) then
                                        zkap = Zkap_m(g,rd,rb,nld,nlb,ibb)
                                        call calc_Jr_opt(Jr_del,g,rb,-lb, rd,ld, ra,la, rc,lc)
                                        call multiply_extfield_2bc(zkap, Jr_del)
                                        delm = delm - sb*calc_delm_sep(zkap,sa,sc,-sb,sd)
                                     end if
                                  end if
                               enddo !ig
                            enddo !rd
                         enddo !rb
                      enddo !nld
                   enddo !nlb
                enddo !ob

                nac = ina+(inc-1)*ida
                if (gblock) then
                   gam = gam*sign_a*sign_c
                   img = op_ir2m(iba)
                   op_elem(img-1 + nac) = sum(gam)
                   call fill_gamdel(gam_field, img-1 + nac, gam)
                end if
                if (pblock) then
                   delp = delp*sign_a*sign_c
                   img = op12_ir2m(iba)
                   op12_elem(img-1 + nac) = sum(delp)
                   call fill_gamdel(delp_field, img-1 + nac, delp)
                end if
                if (mblock) then
                   delm = delm*sign_a*sign_c
                   img = op21_ir2m(iba)
                   op21_elem(img-1 + nac) = sum(delm)
                   call fill_gamdel(delm_field, img-1 + nac, delm)
                end if
             enddo !itc
          enddo !ita
       enddo !nzac
!$OMP End Do
!$OMP End Parallel

       call free_radial_table

       op%mat%elem = op_elem
       op%gam = gam_field
       if (use_del) then
          op%mat12%elem = op12_elem
          op%mat21%elem = op21_elem
          op%del12 = delp_field
          op%del21 = delm_field
       end if
       call deallocate_gamdel(gam_field)
       call deallocate_gamdel(delp_field)
       call deallocate_gamdel(delm_field)

       if (debug < 0) then
          print *, "END GT 2BC - Optimized"
          print *, "====================="
       end if

    end if

    if (abs(debug)==2.or.abs(debug)==4) then

       op%mat%elem = 0

       ! Loop over za and zc using a single loop, knowing z in [0,nzx]
       ! This ensures the density used in the z contractions matches the one used in the r contraction
       do nzac = 1,(nzx+1)**2
          ! Initialize arrays to have zeroed 2bc types
          Zrho_n_dir = zero_2bc
          Zrho_p_dir = zero_2bc
          Zrho_n_exc = zero_2bc
          Zrho_p_exc = zero_2bc
          Zkap_p = zero_2bc
          Zkap_m = zero_2bc

          ! zc cycles [0,nzx] then za increases by 1, repeat
          zc = mod(nzac-1,nzx+1)   ! Equivalent to: do za=0,nzx
          za = (nzac-zc-1)/(nzx+1) !                   do zc=0,nzx

          ! Loop over (d,b) states with a given (k,r,l,s) < ntx
          do itb = 1,nttx
             npb = noo(itb) ! k = Omega+1/2
             rb = nrr(itb); lb = nll(itb); sb = nss(itb)
             nlb = mod(npb-lb+1,2) ! There are only 2 values of l that give an Omega, l = Omega +/- 1/2
             do itd = 1,nttx
                npd = noo(itd)

                if(npb.ne.npd) cycle ! check kb=kd

                rd = nrr(itd); ld = nll(itd); sd = nss(itd)
                nld = mod(npd-ld+1,2)

                ! Loop over (d,b) states with a given (z,par) for states with a given (k,r,l,s)
                ! nzzx = number of such (z,par) states for i_krls, nzz = nzz(n_krls, n_zpar)
                do izb = 1,nzzx(itb)
                   zb  = nzz(itb,izb)
                   ibb = ib_zrls(zb,rb,lb,(sb+1)/2) ! get standard block from combo of QNs
                   jb  = i_zrls(zb,rb,lb,(sb+1)/2) ! get standard state index from combo of QNs
                   idb = db(ibb)
                   isb = isstart(ibb)-1
                   ibbx= ibb + nbx
                   inb = jb - isb

                   do izd = 1,nzzx(itd)
                      zd  = nzz(itd,izd)
                      ibd = ib_zrls(zd,rd,ld,(sd+1)/2)

                      if(ibb.ne.ibd) cycle ! We checked kb=kd, this checks (kb,parb)=(kd,pard) (for rho AND kap)
                      jd  = i_zrls(zd,rd,ld,(sd+1)/2)
                      isd = isstart(ibd)-1
                      ind = jd - isd

                      ndb = ind + (inb-1)*idb ! Vectorized index within block
                      rho_n = rmat(ndb,ibb)*0.5_dp! rho_db
                      rho_p = rmat(ndb,ibbx)*0.5_dp
                      kap_p = kmat(ndb,merge(ibb,ibbx,bminus)) ! kappa_{b \bar{d}}: n for beta-, p for beta+
                      kap_m = kmat(ndb,merge(ibbx,ibb,bminus)) !                    p for beta-, n for beta+

                      ! Loop over gaussians and contract over z, populate Z_db(r,l,k)
                      do g = 1, nspatial
                         call calc_Jz(Jz_dir,g,za,zb,zc,zd)
                         call calc_Jz(Jz_exc,g,za,zb,zd,zc)

                         call add_extfield_2bc(Zrho_n_dir(g,rd,rb,nld,nlb,npb),&
                            scalar_mult_extfield_2bc(Jz_dir, rho_n))
                         call add_extfield_2bc(Zrho_p_dir(g,rd,rb,nld,nlb,npb),&
                            scalar_mult_extfield_2bc(Jz_dir, rho_p))

                         call add_extfield_2bc(Zrho_n_exc(g,rd,rb,nld,nlb,npb),&
                            scalar_mult_extfield_2bc(Jz_exc, rho_n))
                         call add_extfield_2bc(Zrho_p_exc(g,rd,rb,nld,nlb,npb),&
                            scalar_mult_extfield_2bc(Jz_exc, rho_p))

                         if (use_del) then
                            call calc_Jz(Jz_del,g,za,zc,zb,zd)
                            call add_extfield_2bc(Zkap_p(g,rd,rb,nld,nlb,npb),&
                               scalar_mult_extfield_2bc(Jz_del, kap_p))
                            call calc_Jz(Jz_del,g,zb,zd,za,zc)
                            call add_extfield_2bc(Zkap_m(g,rd,rb,nld,nlb,npb),&
                               scalar_mult_extfield_2bc(Jz_del, kap_m))
                         end if
                      enddo !ig
                   enddo ! izd
                enddo !izb
             enddo !itd
          enddo !itb

          ! Loop over ALL states (a,c) to populate Gamma_ac (including TR states)
          do ita_tr = 1,ntx*2
             ! Allow us to use the original HFBTHO quantities without explicit TR states
             if (ita_tr > ntx) then
                ita = ita_tr - ntx
                a_tr = -1
             else
                ita = ita_tr
                a_tr = 1
             end if
             if(za.ne.hnz(ita)) cycle
             ! From HFBTHO (no TR states)
             ra = hnr(ita); la = hnl(ita); sa = hns(ita)
             ! Adjust for TR states
             sa = sa*a_tr; la = la*a_tr
             ! From PNFAM (TR states included)
             iba = ib_itx(ita_tr)
             ida = db(iba)
             isa = isstart(iba)-1
             ina = ita_tr-isa
             ! Sign change from spin<0 TR WFs
             sign_a = 1
             if (ita_tr > ntx .and. hns(ita) < 0) sign_a = -1

             do itc_tr = 1,ntx*2
                if (itc_tr > ntx) then
                   itc = itc_tr - ntx
                   c_tr = -1
                else
                   itc = itc_tr
                   c_tr = 1
                end if
                if(zc.ne.hnz(itc)) cycle
                ! From HFBTHO (no TR states)
                rc = hnr(itc); lc = hnl(itc); sc = hns(itc)
                ! Adjust for TR states
                sc = sc*c_tr; lc = lc*c_tr
                ! From PNFAM (TR states included)
                ibc = ib_itx(itc_tr)
                idc = db(ibc)
                isc = isstart(ibc)-1
                inc = itc_tr-isc

                gblock = (op%mat%ir2c(iba) == ibc) ! Are we in a non-zero block?
                pblock = .false.; mblock = .false.
                if (use_del) then
                   pblock = (op%mat12%ir2c(iba) == ibc)
                   mblock = (op%mat21%ir2c(iba) == ibc)
                end if
                if (.not.(gblock .or. pblock .or. mblock)) cycle

                sign_c = 1
                if (itc_tr > ntx .and. hns(itc) < 0) sign_c = -1

                gam = 0.0_dp
                delp = 0.0_dp
                delm = 0.0_dp

                ! Loop over (d,b) states (k,l,r,s) for the contraction over r.
                ! There are only 2 ls that give a K, loop over K and 2 ls, which fixes s
                do ob = 0,nox ! nox = max(k-1) = max(Omega - 1/2)
                   ibb = ob + 1 ! This should match npb=k=Omega+1/2, ob=k-1=Omega-1/2
                   do nlb = 0,1
                      lb = ob+nlb
                      sb = -2*nlb+1
                      do nld = 0,1
                         ld = ob+nld

                         ! Currents change nl by K,K+1,K-1 only
                         ! This is already taken care of by block structure??
                         ! This condition is never true in trials...
                         !if(la+lb-lc-ld /= op%k+1 .and.&
                         !   la+lb-lc-ld /= op%k   .and.&
                         !   la+lb-lc-ld /= op%k-1 .and.&
                         !   la-lb-lc+ld /= op%k+1 .and.&
                         !   la-lb-lc+ld /= op%k   .and.&
                         !   la-lb-lc+ld /= op%k-1) then
                         !   cycle
                         !end if

                         sd = -2*nld+1
                         sdb = sd + sb

                         sign_db = 1
                         if (sdb == 0) sign_db = -1

                         do rb = 0,nrx
                            if(2*rb+lb.gt.nrlx) cycle ! Make sure the QNs in the loop match with HO states
                            do rd = 0,nrx
                               if(2*rd+ld.gt.nrlx) cycle

                               ! Loop over gaussians and finish the contraction over (r,l)
                               do g = 1,nspatial
                                  if (gblock) then ! always in rblock by construction

                                     ! Non TR states
                                     if(la+lb-lc-ld == op%k+1 .or.&
                                        la+lb-lc-ld == op%k   .or.&
                                        la+lb-lc-ld == op%k-1) then
                                        zrho_nd = Zrho_n_dir(g,rd,rb,nld,nlb,ibb)
                                        zrho_pd = Zrho_p_dir(g,rd,rb,nld,nlb,ibb)
                                        zrho_ne = Zrho_n_exc(g,rd,rb,nld,nlb,ibb)
                                        zrho_pe = Zrho_p_exc(g,rd,rb,nld,nlb,ibb)
                                        call calc_Jr(Jr_dir,g,ra,la, rb, lb, rc,lc, rd, ld)
                                        if (rc==rd .and. lc==ld) then
                                           Jr_exc = Jr_dir
                                        else
                                           call calc_Jr(Jr_exc,g,ra,la, rb, lb, rd,ld, rc, lc)
                                        end if
                                        call multiply_extfield_2bc(zrho_nd, Jr_dir)
                                        call multiply_extfield_2bc(zrho_pd, Jr_dir)
                                        call multiply_extfield_2bc(zrho_ne, Jr_exc)
                                        call multiply_extfield_2bc(zrho_pe, Jr_exc)
                                        gam = gam + calc_gam_sep(zrho_nd,zrho_pd,zrho_ne,zrho_pe,sa,sc,sd,sb,bminus)
                                     end if

                                     ! TR states for (d,b) NOTE: (a,c) TR states ARE looped over, (d,b) are NOT
                                     if(la-lb-lc+ld == op%k+1 .or.&
                                        la-lb-lc+ld == op%k   .or.&
                                        la-lb-lc+ld == op%k-1) then
                                        zrho_nd = Zrho_n_dir(g,rd,rb,nld,nlb,ibb)
                                        zrho_pd = Zrho_p_dir(g,rd,rb,nld,nlb,ibb)
                                        zrho_ne = Zrho_n_exc(g,rd,rb,nld,nlb,ibb)
                                        zrho_pe = Zrho_p_exc(g,rd,rb,nld,nlb,ibb)
                                        if ((lb/=0 .or. ld/=0) .or. (la+lb-lc-ld /= op%k+1 .and.&
                                                                     la+lb-lc-ld /= op%k   .and.&
                                                                     la+lb-lc-ld /= op%k+1)) then
                                           call calc_Jr(Jr_dir,g,ra, la, rb,-lb, rc, lc, rd,-ld)
                                        end if
                                        if (rc==rd .and. lc==-ld) then
                                           Jr_exc = Jr_dir
                                        else
                                           call calc_Jr(Jr_exc,g,ra, la, rb,-lb, rd,-ld, rc, lc)
                                        end if
                                        call multiply_extfield_2bc(zrho_nd, Jr_dir)
                                        call multiply_extfield_2bc(zrho_pd, Jr_dir)
                                        call multiply_extfield_2bc(zrho_ne, Jr_exc)
                                        call multiply_extfield_2bc(zrho_pe, Jr_exc)
                                        gam = gam + sign_db*calc_gam_sep(zrho_nd,zrho_pd,zrho_ne,zrho_pe,sa,sc,-sd,-sb,bminus)
                                     end if

                                  end if
                                  if (pblock) then
                                     ! kappa_{b,dbar}
                                     if (abs(la+lc-lb+ld-op%k) <= 1) then
                                        zkap = Zkap_p(g,rd,rb,nld,nlb,ibb)
                                        call calc_Jr(Jr_del,g,ra,la, rc,lc, rb,lb, rd,-ld)
                                        call multiply_extfield_2bc(zkap, Jr_del)
                                        delp = delp + sd*calc_delp_sep(zkap,sa,sc,sb,-sd)
                                     end if
                                     ! kappa_{bbar,d}
                                     if (abs(la+lc+lb-ld-op%k) <= 1) then
                                        zkap = Zkap_p(g,rd,rb,nld,nlb,ibb)
                                        call calc_Jr(Jr_del,g,ra,la, rc,lc, rb,-lb, rd,ld)
                                        call multiply_extfield_2bc(zkap, Jr_del)
                                        delp = delp - sb*calc_delp_sep(zkap,sa,sc,-sb,sd)
                                     end if
                                  end if
                                  if (mblock) then
                                     ! kappa_{b,dbar}
                                     if (abs(lb-ld-la-lc-op%k) <= 1) then
                                        zkap = Zkap_m(g,rd,rb,nld,nlb,ibb)
                                        call calc_Jr(Jr_del,g,rb,lb, rd,-ld, ra,la, rc,lc)
                                        call multiply_extfield_2bc(zkap, Jr_del)
                                        delm = delm + sd*calc_delm_sep(zkap,sa,sc,sb,-sd)
                                     end if
                                     ! kappa_{bbar,d}
                                     if (abs(-lb+ld-la-lc-op%k) <= 1) then
                                        zkap = Zkap_m(g,rd,rb,nld,nlb,ibb)
                                        call calc_Jr(Jr_del,g,rb,-lb, rd,ld, ra,la, rc,lc)
                                        call multiply_extfield_2bc(zkap, Jr_del)
                                        delm = delm - sb*calc_delm_sep(zkap,sa,sc,-sb,sd)
                                     end if
                                  end if
                               enddo !ig
                            enddo !rd
                         enddo !rb
                      enddo !nld
                   enddo !nlb
                enddo !ob
                nac = ina+(inc-1)*ida
                if (gblock) then
                   gam = gam*sign_a*sign_c
                   img = op%mat%ir2m(iba)
                   op%mat%elem(img-1 + nac) = sum(gam)
                end if
                if (pblock) op%mat12%elem(op%mat12%ir2m(iba)-1 + nac) = sum(delp)*sign_a*sign_c
                if (mblock) op%mat21%elem(op%mat21%ir2m(iba)-1 + nac) = sum(delm)*sign_a*sign_c
                if (debug < 0) then
                   if (abs(sum(gam)) > 1e-16) then
                      nac = ina+(inc-1)*ida
                      img = op%mat%ir2m(iba)
                      write(*,'(L2,2x,3i4,2x,1e30.20, " |O: ", 2i3, " |L: ", 2i3, " |s: ", 2i3, " |r: ", 2i3, " |z: ", 2i3," |p: "&
                      &,2i3," |diff_O,L,S,P: ",4i3)') &
                      &(op%mat%ir2c(iba) == ibc),ita_tr, itc_tr, img-1+nac, sum(gam), 2*la+sa, 2*lc+sc, la, lc, sa, sc, ra,rc, za,zc, &
                      &npar(ita_tr), npar(itc_tr),  2*la+sa - (2*lc+sc), la-lc, sa-sc, npar(ita_tr)-npar(itc_tr)
                   end if
                end if
             enddo !itc
          enddo !ita
       enddo !nzac

       if (debug < 0) then
          print *, "END GT 2BC - Separable"
          print *, "====================="
       end if

    end if
    if (abs(debug)==3.or.abs(debug)==4) then

       op%mat%elem = 0

       ! Run over (a,c) to populate gamma_ac and delta_ac (TR states as well)
       do ita_tr = 1,ntx*2
          if (ita_tr > ntx) then
             ita = ita_tr - ntx
             a_tr = -1
          else
             ita = ita_tr
             a_tr = 1
          end if
          ra = hnr(ita); za = hnz(ita); la = hnl(ita); sa = hns(ita)
          sa = sa*a_tr; la = la*a_tr
          iba = ib_itx(ita_tr)
          ida = db(iba)
          isa = isstart(iba)-1
          ina = ita_tr-isa

          sign_a = 1
          if (ita_tr > ntx .and. hns(ita) < 0) sign_a = -1

          do itc_tr = 1,ntx*2
             if (itc_tr > ntx) then
                itc = itc_tr - ntx
                c_tr = -1
             else
                itc = itc_tr
                c_tr = 1
             end if
             rc = hnr(itc); zc = hnz(itc); lc = hnl(itc); sc = hns(itc)
             sc = sc*c_tr; lc = lc*c_tr
             ibc = ib_itx(itc_tr)
             idc = db(ibc)
             isc = isstart(ibc)-1
             inc = itc_tr-isc

             gblock = (op%mat%ir2c(iba) == ibc) ! Are we in a non-zero block?
             pblock = .false.; mblock = .false.
             if (use_del) then
                pblock = (op%mat12%ir2c(iba) == ibc)
                mblock = (op%mat21%ir2c(iba) == ibc)
             end if
             if (.not.(gblock .or. pblock .or. mblock)) cycle

             sign_c = 1
             if (itc_tr > ntx .and. hns(itc) < 0) sign_c = -1

             gam1 = 0
             delp = 0
             delm = 0

             ! Run over (b,d) to contract with density_db (Omega > 0)
             do itb = 1,ntx
                rb = hnr(itb); zb = hnz(itb); lb = hnl(itb); sb = hns(itb)
                ibb = ib_itx(itb)
                idb = db(ibb)
                isb = isstart(ibb)-1
                inb = itb-isb
                do itd = 1,ntx
                   rd = hnr(itd); zd = hnz(itd); ld = hnl(itd); sd = hns(itd)
                   ibd = ib_itx(itd)
                   idd = db(ibd)
                   isd = isstart(ibd)-1
                   ind = itd-isd

                   sdb = sb+sd

                   if (ibd /= ibb) cycle ! rho is block diagonal, and so is kap(b,dbar)

                   ! Column major counter WITHIN the block
                   ! Note: idb and idd are equal for kap, since it connects blocks with same |Omega|
                   ! Note: rk = 2*V'V, the 2 due to implicit TR ("m-projection")
                   ! Note: ak = 1/2(-U'V), the 1/2 due to "symmetrization"??, the minus for rho_tilde
                   ndb = ind + (inb-1)*idd

                   rho_n = rmat(ndb,ibd)*0.5_dp! rho_db
                   rho_p = rmat(ndb,ibd+nbx)*0.5_dp
                   kap_p = kmat(ndb,merge(ibd,ibd+nbx,bminus)) ! kappa_{b \bar{d}}: n for beta-, p for beta+
                   kap_m = kmat(ndb,merge(ibd+nbx,ibd,bminus)) !                    p for beta-, n for beta+

                   sign_db = 1
                   if (sdb == 0) sign_db = -1

                   do g = 1,nspatial
                      if (gblock) then
                         call calc_Jz(Jz_dir,g,za,zb,zc,zd)
                         call calc_Jz(Jz_exc,g,za,zb,zd,zc)
                         call calc_Jr(Jr_dir,g,ra,la, rb, lb, rc,lc, rd, ld)
                         call calc_Jr(Jr_exc,g,ra,la, rb, lb, rd,ld, rc, lc)
                         call multiply_extfield_2bc(Jz_dir, Jr_dir)
                         call multiply_extfield_2bc(Jz_exc, Jr_exc)
                         gam1 = gam1 + calc_gam(Jz_dir,Jz_exc,sa,sc,sd,sb,rho_p,rho_n,bminus)
                         ! TR states for (d,b) NOTE: (a,c) TR states ARE looped over, (d,b) are NOT
                         call calc_Jz(Jz_dir,g,za,zb,zc,zd)
                         call calc_Jz(Jz_exc,g,za,zb,zd,zc)
                         call calc_Jr(Jr_dir,g,ra,la,rb,-lb,rc, lc,rd,-ld)
                         call calc_Jr(Jr_exc,g,ra,la,rb,-lb,rd,-ld,rc, lc)
                         call multiply_extfield_2bc(Jz_dir, Jr_dir)
                         call multiply_extfield_2bc(Jz_exc, Jr_exc)
                         gam1 = gam1 + sign_db*calc_gam(Jz_dir,Jz_exc,sa,sc,-sd,-sb,rho_p,rho_n,bminus)
                      end if
                      if (pblock) then
                         call calc_Jz(Jz_del,g,za,zc,zb,zd)
                         call calc_Jr(Jr_del,g,ra,la, rc,lc, rb,lb, rd,-ld)
                         call multiply_extfield_2bc(Jr_del, Jz_del)
                         delp = delp + sd*kap_p*calc_delp_sep(Jr_del,sa,sc,sb,-sd)
                         call calc_Jr(Jr_del,g,ra,la, rc,lc, rb,-lb, rd,ld)
                         call multiply_extfield_2bc(Jr_del, Jz_del)
                         delp = delp - sb*kap_p*calc_delp_sep(Jr_del,sa,sc,-sb,sd)
                      end if
                      if (mblock) then
                         call calc_Jz(Jz_del,g,zb,zd,za,zc)
                         call calc_Jr(Jr_del,g,rb,lb, rd,-ld, ra,la, rc,lc)
                         call multiply_extfield_2bc(Jr_del, Jz_del)
                         delm = delm + sd*kap_m*calc_delm_sep(Jr_del,sa,sc,sb,-sd)
                         call calc_Jr(Jr_del,g,rb,-lb, rd,ld, ra,la, rc,lc)
                         call multiply_extfield_2bc(Jr_del, Jz_del)
                         delm = delm - sb*kap_m*calc_delm_sep(Jr_del,sa,sc,-sb,sd)
                      end if
                   end do ! spatial terms g
                end do ! d (row)
             end do ! b (col)
             ! inc is block state index, from 1 to ndc
             nac = ina+(inc-1)*ida
             if (gblock) then
                gam1 = gam1*sign_a*sign_c
                img = op%mat%ir2m(iba)
                op%mat%elem(img-1 + nac) = gam1
             end if
             if (pblock) op%mat12%elem(op%mat12%ir2m(iba)-1 + nac) = sum(delp)*sign_a*sign_c
             if (mblock) op%mat21%elem(op%mat21%ir2m(iba)-1 + nac) = sum(delm)*sign_a*sign_c

             if (debug < 0) then
                if (abs(gam1) > 1e-16) then
                   nac = ina+(inc-1)*ida
                   img = op%mat%ir2m(iba)
                   write(*,'(L2,2x,3i4,2x,1e30.20, " |O: ", 2i3, " |L: ", 2i3, " |s: ", 2i3, " |r: ", 2i3, " |z: ", 2i3," |p: "&
                   &,2i3," |diff_O,L,S,P: ",4i3)') &
                   &(op%mat%ir2c(iba) == ibc),ita_tr, itc_tr, img-1+nac, gam1, 2*la+sa, 2*lc+sc, la, lc, sa, sc, ra,rc, za,zc, &
                   &npar(ita_tr), npar(itc_tr),  2*la+sa - (2*lc+sc), la-lc, sa-sc, npar(ita_tr)-npar(itc_tr)
                end if
             end if
          end do ! c (col)
       end do ! a (row)

       if (debug < 0) then
          print *, "END GT 2BC - Not Separable"
          print *, "====================="
       end if

    end if ! DEBUG OR NOT

#ifdef USE_HBLAS
#if USE_HBLAS==1
   ! Reorder rows AND cols to match new basis order
   call reorder_blockmatrix_basis(op%mat, new_order, 'a')
   call reorder_gamdel_basis(op%gam, op%mat, new_order, 'a')
   if (use_del) then
      call reorder_gamdel_basis(op%del12, op%mat12, new_order, 'a')
      call reorder_gamdel_basis(op%del21, op%mat21, new_order, 'a')
      call reorder_blockmatrix_basis(op%mat12, new_order, 'a')
      call reorder_blockmatrix_basis(op%mat21, new_order, 'a')
   end if
#endif
#endif

  end subroutine effective_2bc_extfield

  !------------------------------------------------------------------------------
  !> Add the pairing fields of the contact current to op%mat12 and op%mat21.
  !>
  !> For the mean field, the contact current is the GT operator times the density. For the pairing
  !> field, two like nucleons at the same point are in a spin singlet, kappa(rs,rs') = (i sigma_y)_{ss'}
  !> kappa(r) with kappa(r) = kappa(r up, r down). On a singlet both spin structures in the current
  !> reduce to sigma of one nucleon, and the result again depends only on cd = d1 + 2*d2:
  !>
  !>    Delta(+)_ac = 4*caux*cd * int phi_a^* phi_c^* (sigma_K i sigma_y)_{sa,sc} kappa(r)
  !>    Delta(-)_ac = 4*caux*cd * int phi_a   phi_c   (i sigma_y sigma_K)_{sa,sc} kappa(r)
  !>
  !> with kappa(r) of the species destroyed for Delta(+), and of the species created for Delta(-).
  !>
  !> For the spin-dipole operators [r sigma]_JK, sigma_K is replaced by -sqrt(3)*sum_m <1m 1K-m|JK> r_m sigma_{K-m}
  !> (the minus sign is that between GT and the 1-body operator -sigma), for RS0I and RS1I multiplied by I(r).
  !------------------------------------------------------------------------------
  subroutine contact_2bc_pairing(op, ifunc)
    use type_extfield
    use type_extfield_2bc, only : caux, cd, init_extfield_2bc_type
    use hfb_solution, only : wf, wdcori, nl, ns, nghl, kmat, nbx, new_order, y, z
    use pnfam_extfield_2bc_fast, only : clebsch11
    use type_blockmatrix, only : blockmatrix, nb, db, isstart

    implicit none
    type(external_field), intent(inout) :: op
    real(dp), intent(in), optional :: ifunc(nghl) !< I(r) on the grid, only for RS0I and RS1I

    real(dp), parameter :: isy(2,2) = reshape((/0.0_dp,-1.0_dp, 1.0_dp,0.0_dp/), (/2,2/)) ! spin 1=up, 2=down
    real(dp), parameter :: cr2 = sqrt(2.0_dp)
    real(dp) :: kap_p(nghl), kap_m(nghl), g(nghl), c
    integer  :: ibq, m, jj

    call init_extfield_2bc_type(.false.)
    if (abs(cd) < 1e-10_dp) return

    ibq = merge(0, nbx, op%beta_minus)   ! Offset in kmat of the species destroyed
    kap_p = local_kappa(ibq)
    kap_m = local_kappa(nbx-ibq)         ! Species created

    if (op%label == 'GT') then
       call add_matrix_elements(op%mat12, matmul(pauli(op%k), isy), kap_p, 0)
       call add_matrix_elements(op%mat21, matmul(isy, pauli(op%k)), kap_m, 0)
    else
       read(op%label(3:3),*) jj
       do m=-1,1
          c = -clebsch11(jj, m, op%k-m)
          if (c == 0.0_dp) cycle
          if (m == 0) g = c*z
          if (m /= 0) g = -m*c/(cr2*y) ! y = 1/(distance from the z axis)
          if (op%label(4:4) == 'I') g = g*ifunc
          call add_matrix_elements(op%mat12, matmul(pauli(op%k-m), isy), g*kap_p,  m)
          call add_matrix_elements(op%mat21, matmul(isy, pauli(op%k-m)), g*kap_m, -m)
       end do
    end if

  contains

    ! Spherical component k of sigma
    function pauli(k) result(sigk)
      integer, intent(in) :: k
      real(dp) :: sigk(2,2)
      sigk = 0
      select case (k)
         case ( 0); sigk(1,1) =  1.0_dp; sigk(2,2) = -1.0_dp
         case ( 1); sigk(1,2) = -cr2
         case (-1); sigk(2,1) =  cr2
      end select
    end function pauli

    ! kappa(r up, r down). The +Omega and -Omega states give the same contribution for spin up and down.
    function local_kappa(ib0) result(k)
      integer, intent(in) :: ib0
      real(dp) :: k(nghl)
      integer :: ib, i, j, i1, j1, i0
      k = 0
      do ib=1, nb/2
         i0 = isstart(ib) - 1
         do j=1, db(ib)
            do i=1, db(ib)
               if (ns(i0+i) /= ns(i0+j)) cycle
               i1 = i; j1 = j
#ifdef USE_HBLAS
#if USE_HBLAS==1
               i1 = new_order(i0+i) - i0; j1 = new_order(i0+j) - i0 ! kmat has the original order
#endif
#endif
               k = k + kmat(i1+(j1-1)*db(ib), ib0+ib)*wf(:,i0+i)*wf(:,i0+j)
            end do
         end do
      end do
      k = k*wdcori ! strip the integration weights
    end function local_kappa

    subroutine add_matrix_elements(mat, spin, kap_r, dl)
      type(blockmatrix), intent(inout) :: mat
      real(dp), intent(in) :: spin(2,2), kap_r(nghl)
      integer, intent(in) :: dl !< l_a + l_c
      integer :: ib, ic, i, j, ia1, ic1
      real(dp) :: s
      do ib=1, nb
         ic = mat%ir2c(ib)
         if (ic == 0) cycle
         do j=1, db(ic)
            ic1 = isstart(ic) - 1 + j
            do i=1, db(ib)
               ia1 = isstart(ib) - 1 + i
               if (nl(ia1)+nl(ic1) /= dl) cycle
               s = spin(merge(1,2,ns(ia1)>0), merge(1,2,ns(ic1)>0))
               if (s == 0.0_dp) cycle
               mat%elem(mat%ir2m(ib)-1 + i+(j-1)*db(ib)) = mat%elem(mat%ir2m(ib)-1 + i+(j-1)*db(ib)) &
                  + 4.0_dp*caux*cd*s*sum(wf(:,ia1)*wf(:,ic1)*kap_r)
            end do
         end do
      end do
    end subroutine add_matrix_elements

  end subroutine contact_2bc_pairing

end module pnfam_extfield_2bc
