  !======================================================================!
  !                  LAGRANGIAN PARTICLE TRACKING                        !
  !----------------------------------------------------------------------!
  !                         Bruño Fraga                                  !
  !                      Cardiff Uni 2013-2017                           !
  !                        Stanford Uni 2018                             !
  !                     Uni of Birmingham 2019-2024                      !
  !======================================================================!
  !######################################################################!
module multiflow3d_LPT
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use mpi_f08, only : mpi_comm_world, mpi_double_precision
  use multidata, only: multidom
  use multiflow3d_collison, only: collision_particle, collision_walls
  use multiflow3d_mpi, only : ierr, nprocs
  use omp_lib, only : omp_get_num_threads, &
       omp_get_thread_num, &
       omp_set_num_threads
  use multiflow3d_delta_func, only : ddh_gpu, dh_gpu
  implicit none
  private

  public :: particle_tracking, final_LPT

contains

  subroutine particle_tracking(wop_pt, vop_pt, id, Lcol,Lcolwall, PSIcell, &
       rhop_loc, np_loc, xp_loc,yp_loc,zp_loc, uop_loc,vop_loc, &
       wop_loc,dp_loc, uop_pt, up_pt,vp_pt,wp_pt, Fpu,Fpv,Fpw, order, &
       pl, Re,las,lenergy,alfapr,dens,dt,gx,gy,gz,nbp,dom_id,dom,&
       xpg_loc,ypg_loc,zpg_loc,vopg_loc, wopg_loc,rhopg_loc,npg_loc,&
       uopg_loc,dpg_loc,k_n,yst,yen,zst,zen,bc_s,bc_n,bc_b,bc_t)
    !
    !  Calculates particles' velocities and the resulting source terms.
    !
    !  GPU structure, per block:
    !    kernel 1 - locate, interpolate, new particle velocity, collisions,
    !               force. Fields and particle positions/velocities are only
    !               READ here, so no particle can see another's update.
    !    kernel 2 - spread forces onto ustar/vstar/wstar (atomics), then
    !               advance the particles.
    !  dom(ib)%... is never referenced on the device: scalars are copied to
    !  locals and arrays are reached through mapped pointer aliases.
    !  Routines called inside kernel 1 (dh_gpu, ddh_gpu, collision_*) carry
    !  their own "omp declare target" directive in their own modules.
    !######################################################################!

    real(dp), dimension(:), intent(in) :: uop_pt, wop_pt, vop_pt   ! unused; kept for the call site
    integer, allocatable, dimension(:), intent(inout) ::  id
    real(dp), allocatable, dimension(:), intent(in) :: rhop_loc
    logical , intent(in) :: PSIcell, Lcol,Lcolwall
    integer , intent(in) :: np_loc
    real(dp), allocatable, dimension(:), intent(inout):: xp_loc,yp_loc,zp_loc
    real(dp),  allocatable,  dimension(:), intent(inout) :: uop_loc,vop_loc, wop_loc
    real(dp),  allocatable, dimension(:), intent(in) :: dp_loc
    real(dp), allocatable, dimension(:), intent(inout) :: up_pt,vp_pt,wp_pt
    real(dp), allocatable, dimension(:), intent(inout) :: Fpu,Fpv,Fpw
    integer , intent(in) :: order, pl
    real(dp) , intent(in) :: Re
    logical , intent(in) :: las, lenergy
    real(dp) , intent(in) :: alfapr, dens
    real(dp) , intent(in) :: dt,gx,gy,gz
    integer , intent(in) :: nbp
    integer, allocatable, dimension(:), intent(in) :: dom_id
    type (multidom), pointer, dimension(:), intent(in) :: dom

    real(dp), allocatable, dimension(:),intent(inout):: xpg_loc,ypg_loc,zpg_loc, &
         vopg_loc, wopg_loc,rhopg_loc
    integer,intent(in) :: npg_loc
    real(dp), allocatable, dimension(:),intent(inout):: uopg_loc,dpg_loc
    real(dp) ,intent(in):: k_n
    real(dp) ,intent(in):: yst,yen,zst,zen
    integer ,intent(in):: bc_s,bc_n,bc_b,bc_t

    integer  :: i, j, k, l, ib, m, nblk, ni, nj, nk
    integer  :: ius, iue, ics, ice, jvs, jve, jcs, jce, kws, kwe, kcs, kce
    real(dp) :: dx, dy, dz, x0, y0, z0, Vcell, coef
    real(dp) :: rx, ry, rz, xl, yl, zl, del
    real(dp) :: ui, vi, wi, uoi, voi, woi
    real(dp) :: dudy, dudz, dvdx, dvdz, dwdx, dwdy, wx, wy, wz
    real(dp) :: a, b, c, slip, REp, Cd, gamma_p, gp5
    logical  :: made_ghosts
    integer, allocatable, dimension(:) :: ip, jp, kp, ipu, jpv, kpw

    ! Flat aliases of dom(ib) components (pointers keep the original bounds).
    ! Add CONTIGUOUS if the multidom components are allocatable.
    real(dp), pointer :: uoo(:,:,:), voo(:,:,:), woo(:,:,:)
    real(dp), pointer :: ust(:,:,:), vst(:,:,:), wst(:,:,:), rhof(:,:,:)
    real(dp), pointer :: xf(:), yf(:), zf(:), xc(:), yc(:), zc(:)
    real(dp), target  :: rho_dummy(1,1,1)    ! stands in for dens when it isn't needed

    allocate (ip(np_loc),jp(np_loc),kp(np_loc))
    allocate (ipu(np_loc),jpv(np_loc),kpw(np_loc))
    allocate (up_pt(np_loc),vp_pt(np_loc),wp_pt(np_loc))
    allocate (Fpu(np_loc),Fpv(np_loc),Fpw(np_loc))
    Fpu = 0.0_dp        ! previously undefined for passive and out-of-block
    Fpv = 0.0_dp        ! particles, but still gathered by final_LPT
    Fpw = 0.0_dp
    rho_dummy = 1.0_dp

    ! Ghost arrays are mapped and passed to collision_particle, so they must
    ! be allocated even when npg_loc == 0
    made_ghosts = .not. allocated(xpg_loc)
    if (made_ghosts) allocate (xpg_loc(0), ypg_loc(0), zpg_loc(0), uopg_loc(0), &
         vopg_loc(0), wopg_loc(0), dpg_loc(0), rhopg_loc(0))

    select case (order)
    case (1, 5, 7)      ! kernels with support |r| < 1.5
       m = 1
    case default        ! 2, 3, 4, 6 as before; 8 used to leave m undefined
       m = 2
    end select

    ! Particle data: one transfer per call instead of one per kernel launch
    !$omp target data                                                       &
    !$omp   map(to:     id, dom_id, dp_loc, rhop_loc,                        &
    !$omp               xpg_loc, ypg_loc, zpg_loc, uopg_loc, vopg_loc,       &
    !$omp               wopg_loc, dpg_loc, rhopg_loc)                        &
    !$omp   map(tofrom: xp_loc, yp_loc, zp_loc, uop_loc, vop_loc, wop_loc,   &
    !$omp               Fpu, Fpv, Fpw)                                       &
    !$omp   map(alloc:  up_pt, vp_pt, wp_pt, ip, jp, kp, ipu, jpv, kpw)

    !loop in domains
    do ib = 1, nbp

       ! no particles in this block -> don't ship its fields to the GPU
       nblk = count(id(1:np_loc) == dom_id(ib))
       if (nblk == 0) cycle

       dx = dom(ib)%dx
       dy = dom(ib)%dy
       dz = dom(ib)%dz
       Vcell = dx*dy*dz
       ni = dom(ib)%ttc_i
       nj = dom(ib)%ttc_j
       nk = dom(ib)%ttc_k
       x0 = dom(ib)%x(dom(ib)%isp-1)
       y0 = dom(ib)%y(dom(ib)%jsp-1)
       z0 = dom(ib)%z(dom(ib)%ksp-1)

       uoo  => dom(ib)%uoo
       voo  => dom(ib)%voo
       woo  => dom(ib)%woo
       ust  => dom(ib)%ustar
       vst  => dom(ib)%vstar
       wst  => dom(ib)%wstar
       ! dens is only read for variable density; otherwise don't touch it
       ! (it may not be allocated) or ship a full 3D field to the GPU
       if (lenergy .or. las) then
          rhof => dom(ib)%dens
       else
          rhof => rho_dummy
       end if
       xf   => dom(ib)%x
       yf   => dom(ib)%y
       zf   => dom(ib)%z
       xc   => dom(ib)%xc
       yc   => dom(ib)%yc
       zc   => dom(ib)%zc

       !$omp target data                                                    &
       !$omp   map(to:     uoo, voo, woo, rhof, xf, yf, zf, xc, yc, zc)     &
       !$omp   map(tofrom: ust, vst, wst)

       !=================================================================
       ! Kernel 1: particle velocities and forces (fields read-only)
       !=================================================================
       !$omp target teams distribute parallel do                            &
       !$omp   private(i, j, k, ius, iue, ics, ice, jvs, jve, jcs, jce,      &
       !$omp           kws, kwe, kcs, kce, rx, ry, rz, xl, yl, zl, del,      &
       !$omp           ui, vi, wi, uoi, voi, woi,                            &
       !$omp           dudy, dudz, dvdx, dvdz, dwdx, dwdy, wx, wy, wz,       &
       !$omp           a, b, c, slip, REp, Cd, gamma_p, gp5)
       do l = 1, np_loc
          if (id(l) /= dom_id(ib)) cycle          ! particle not in this block

          xl = xp_loc(l)
          yl = yp_loc(l)
          zl = zp_loc(l)

          ip(l) = int((xl - x0 - 1.0e-12_dp)/dx) + 1 + pl
          jp(l) = int((yl - y0 - 1.0e-12_dp)/dy) + 1 + pl
          kp(l) = int((zl - z0 - 1.0e-12_dp)/dz) + 1 + pl

          ! locate the u, v and w nodes
          ipu(l) = merge(ip(l), ip(l)-1, xl > xc(ip(l)))
          jpv(l) = merge(jp(l), jp(l)-1, yl > yc(jp(l)))
          kpw(l) = merge(kp(l), kp(l)-1, zl > zc(kp(l)))

          rx = max(dp_loc(l), dx)
          ry = max(dp_loc(l), dy)
          rz = max(dp_loc(l), dz)

          ! Ball: *cs:*ce = cell-centred nodes, ius/jvs/kws = staggered nodes
          call stencil_1d(order, m, nint(rx/dx), ni, ip(l), ipu(l), ics, ice, ius, iue)
          call stencil_1d(order, m, nint(ry/dy), nj, jp(l), jpv(l), jcs, jce, jvs, jve)
          call stencil_1d(order, m, nint(rz/dz), nk, kp(l), kpw(l), kcs, kce, kws, kwe)

          ! u nodes at (x, yc, zc): interpolated old/star velocity, du/dy, du/dz
          uoi = 0.0_dp;  ui = 0.0_dp;  dudy = 0.0_dp;  dudz = 0.0_dp
          do k = kcs, kce
             do j = jcs, jce
                do i = ius, iue
                   del  = dh_gpu(rx,ry,rz, xf(i),yc(j),zc(k), xl,yl,zl, order)
                   uoi  = uoi + uoo(i,j,k)*del
                   ui   = ui  + ust(i,j,k)*del
                   dudy = dudy + uoo(i,j,k)*ddh_gpu(rx,ry,rz, xf(i),yc(j),zc(k), xl,yl,zl, order, 2)
                   dudz = dudz + uoo(i,j,k)*ddh_gpu(rx,ry,rz, xf(i),yc(j),zc(k), xl,yl,zl, order, 3)
                end do
             end do
          end do

          ! v nodes at (xc, y, zc): dv/dx, dv/dz
          voi = 0.0_dp;  vi = 0.0_dp;  dvdx = 0.0_dp;  dvdz = 0.0_dp
          do k = kcs, kce
             do j = jvs, jve
                do i = ics, ice
                   del  = dh_gpu(rx,ry,rz, xc(i),yf(j),zc(k), xl,yl,zl, order)
                   voi  = voi + voo(i,j,k)*del
                   vi   = vi  + vst(i,j,k)*del
                   dvdx = dvdx + voo(i,j,k)*ddh_gpu(rx,ry,rz, xc(i),yf(j),zc(k), xl,yl,zl, order, 1)
                   dvdz = dvdz + voo(i,j,k)*ddh_gpu(rx,ry,rz, xc(i),yf(j),zc(k), xl,yl,zl, order, 3)
                end do
             end do
          end do

          ! w nodes at (xc, yc, z): dw/dx, dw/dy
          woi = 0.0_dp;  wi = 0.0_dp;  dwdx = 0.0_dp;  dwdy = 0.0_dp
          do k = kws, kwe
             do j = jcs, jce
                do i = ics, ice
                   del  = dh_gpu(rx,ry,rz, xc(i),yc(j),zf(k), xl,yl,zl, order)
                   woi  = woi + woo(i,j,k)*del
                   wi   = wi  + wst(i,j,k)*del
                   dwdx = dwdx + woo(i,j,k)*ddh_gpu(rx,ry,rz, xc(i),yc(j),zf(k), xl,yl,zl, order, 1)
                   dwdy = dwdy + woo(i,j,k)*ddh_gpu(rx,ry,rz, xc(i),yc(j),zf(k), xl,yl,zl, order, 2)
                end do
             end do
          end do

          ! vorticity
          wx = dwdy - dvdz
          wy = dudz - dwdx
          wz = dvdx - dudy

          ! slip velocity and drag coefficient
          a = uop_loc(l) - ui
          b = vop_loc(l) - vi
          c = wop_loc(l) - wi
          slip = sqrt(a*a + b*b + c*c)
          REp  = max(dp_loc(l)*slip*Re, 1.0e-12_dp)   ! REp = 0 gave Cd = Inf -> NaN
          if (REp <= 800.0_dp) then
             Cd = 24.0_dp*(1.0_dp + 0.15_dp*REp**0.687_dp)/REp
          else
             Cd = 0.44_dp
          end if

          if (lenergy .or. las) then
             gamma_p = rhop_loc(l)/rhof(ip(l),jp(l),kp(l))   ! variable density
          else
             gamma_p = rhop_loc(l)/dens                       ! constant density
          end if
          gp5 = gamma_p + 0.5_dp

          if (dp_loc(l) < 1.0e-5_dp) then
             ! particles with dp < 10 um treated as passive (Aleks 05/2022)
             up_pt(l) = ui
             vp_pt(l) = vi
             wp_pt(l) = wi
          else
             up_pt(l) = uop_loc(l) + dt*( gx*(gamma_p - 1.0_dp)/gp5   &  ! buoyancy
                  + 1.5_dp/gp5*(ui - uoi)/dt                     &  ! fluid stress + added mass
                  - 0.75_dp/(dp_loc(l)*gp5)*Cd*slip*a            &  ! drag
                  - 0.53_dp/gp5*(b*wz - c*wy) )                     ! lift
             vp_pt(l) = vop_loc(l) + dt*( gy*(gamma_p - 1.0_dp)/gp5   &
                  + 1.5_dp/gp5*(vi - voi)/dt                     &
                  - 0.75_dp/(dp_loc(l)*gp5)*Cd*slip*b            &
                  - 0.53_dp/gp5*(c*wx - a*wz) )
             wp_pt(l) = wop_loc(l) + dt*( gz*(gamma_p - 1.0_dp)/gp5   &
                  + 1.5_dp/gp5*(wi - woi)/dt                     &
                  - 0.75_dp/(dp_loc(l)*gp5)*Cd*slip*c            &
                  - 0.53_dp/gp5*(a*wy - b*wx) )
          end if

          if (Lcolwall) call collision_walls(l, rhop_loc, yp_loc, zp_loc, dp_loc,   &
               up_pt, vp_pt, wp_pt, k_n, yst, yen,    &
               zst, zen, bc_s, bc_n, bc_b, bc_t, dt)

          ! Reads other particles' xp_loc/uop_loc: safe, nothing writes them here
          if (Lcol) call collision_particle(l, xpg_loc, ypg_loc, zpg_loc, vopg_loc, &
               wopg_loc, rhopg_loc, xp_loc, yp_loc,    &
               zp_loc, uop_loc, vop_loc, wop_loc, id,  &
               rhop_loc, dp_loc, up_pt, vp_pt, wp_pt,  &
               np_loc, npg_loc, uopg_loc, dpg_loc,     &
               k_n, dt, nbp, dom_id)

          if (dp_loc(l) >= 1.0e-5_dp) then
             ! slip after collisions (Cd deliberately not recomputed, as before)
             a = up_pt(l) - ui
             b = vp_pt(l) - vi
             c = wp_pt(l) - wi
             slip = sqrt(a*a + b*b + c*c)

             Fpu(l) = -( 1.5_dp/gp5*(ui - uoi)/dt - 0.75_dp/(dp_loc(l)*gp5)*Cd*slip*a  &
                  - 0.53_dp/gp5*(b*wz - c*wy) )
             Fpv(l) = -( 1.5_dp/gp5*(vi - voi)/dt - 0.75_dp/(dp_loc(l)*gp5)*Cd*slip*b  &
                  - 0.53_dp/gp5*(c*wx - a*wz) )
             Fpw(l) = -( 1.5_dp/gp5*(wi - woi)/dt - 0.75_dp/(dp_loc(l)*gp5)*Cd*slip*c  &
                  - 0.53_dp/gp5*(a*wy - b*wx) )
          end if
       end do
       !$omp end target teams distribute parallel do

       !=================================================================
       ! Kernel 2: spread forces onto ustar/vstar/wstar, advance particles
       !=================================================================
       !$omp target teams distribute parallel do                            &
       !$omp   private(i, j, k, ius, iue, ics, ice, jvs, jve, jcs, jce,      &
       !$omp           kws, kwe, kcs, kce, rx, ry, rz, xl, yl, zl, del, coef)
       do l = 1, np_loc
          if (id(l) /= dom_id(ib)) cycle

          if (dp_loc(l) >= 1.0e-5_dp) then            ! passive tracers exert no force
             xl = xp_loc(l)                            ! position at start of step
             yl = yp_loc(l)
             zl = zp_loc(l)
             coef = dt*alfapr*(3.1416_dp*dp_loc(l)**3/6.0_dp)/Vcell   ! dt*alfapr*Vp/Vcell

             if (PSIcell) then
                !$omp atomic update
                ust(ipu(l),jp(l),kp(l)) = ust(ipu(l),jp(l),kp(l)) + coef*Fpu(l)
                !$omp atomic update
                vst(ip(l),jpv(l),kp(l)) = vst(ip(l),jpv(l),kp(l)) + coef*Fpv(l)
                !$omp atomic update
                wst(ip(l),jp(l),kpw(l)) = wst(ip(l),jp(l),kpw(l)) + coef*Fpw(l)
             else
                rx = max(dp_loc(l), dx)
                ry = max(dp_loc(l), dy)
                rz = max(dp_loc(l), dz)
                call stencil_1d(order, m, nint(rx/dx), ni, ip(l), ipu(l), ics, ice, ius, iue)
                call stencil_1d(order, m, nint(ry/dy), nj, jp(l), jpv(l), jcs, jce, jvs, jve)
                call stencil_1d(order, m, nint(rz/dz), nk, kp(l), kpw(l), kcs, kce, kws, kwe)

                do k = kcs, kce
                   do j = jcs, jce
                      do i = ius, iue
                         del = dh_gpu(rx,ry,rz, xf(i),yc(j),zc(k), xl,yl,zl, order)
                         !$omp atomic update
                         ust(i,j,k) = ust(i,j,k) + coef*Fpu(l)*del
                      end do
                   end do
                end do

                do k = kcs, kce
                   do j = jvs, jve
                      do i = ics, ice
                         del = dh_gpu(rx,ry,rz, xc(i),yf(j),zc(k), xl,yl,zl, order)
                         !$omp atomic update
                         vst(i,j,k) = vst(i,j,k) + coef*Fpv(l)*del
                      end do
                   end do
                end do

                do k = kws, kwe
                   do j = jcs, jce
                      do i = ics, ice
                         del = dh_gpu(rx,ry,rz, xc(i),yc(j),zf(k), xl,yl,zl, order)
                         !$omp atomic update
                         wst(i,j,k) = wst(i,j,k) + coef*Fpw(l)*del
                      end do
                   end do
                end do
             end if
          end if

          ! update previous-step velocity and particle position
          uop_loc(l) = up_pt(l)
          vop_loc(l) = vp_pt(l)
          wop_loc(l) = wp_pt(l)
          xp_loc(l)  = xp_loc(l) + up_pt(l)*dt
          yp_loc(l)  = yp_loc(l) + vp_pt(l)*dt
          zp_loc(l)  = zp_loc(l) + wp_pt(l)*dt
       end do
       !$omp end target teams distribute parallel do

       !$omp end target data
    end do      !end loop in domains
    !$omp end target data

    ! Moved out of the block loop (was freed after the first block)
    if (npg_loc > 0 .or. made_ghosts) then
       deallocate (xpg_loc,ypg_loc,zpg_loc)
       deallocate (uopg_loc,vopg_loc,wopg_loc)
       deallocate (dpg_loc,rhopg_loc)
    end if

    deallocate (ip,jp,kp,ipu,jpv,kpw)
    deallocate (up_pt,vp_pt,wp_pt)
    deallocate (id)

  end subroutine particle_tracking

  !##########################################################################
  subroutine final_LPT(Wop_pt, vop_pt, ptsinproc, rhop_loc, rho_pt, xp_pt,yp_pt,zp_pt, &
       dp_pt, np_loc, Fu,Fv,Fw, xp_loc,yp_loc,zp_loc, uop_loc,vop_loc,wop_loc, dp_loc, &
       uop_pt, Fpu,Fpv,Fpw)
    !     sends backp(l) to master processor   (unchanged)
    !#########################################################################

    real(dp), dimension(:), intent(in) :: wop_pt, vop_pt
    integer, dimension(:), intent(in) ::    ptsinproc
    real(dp), allocatable, dimension(:), intent(inout) :: rhop_loc
    real(dp), dimension(:), intent(in) :: rho_pt
    real(dp), dimension(:), intent(in) :: xp_pt,yp_pt,zp_pt, uop_pt
    real(dp), dimension(:), intent(in) :: dp_pt
    integer , intent(in) :: np_loc
    real(dp), dimension(:), intent(in) :: Fu,Fv,Fw
    real(dp), allocatable, dimension(:), intent(inout) :: xp_loc,yp_loc,zp_loc
    real(dp), allocatable, dimension(:), intent(inout) :: uop_loc,vop_loc,wop_loc, dp_loc
    real(dp), allocatable, dimension(:), intent(inout) :: Fpu,Fpv,Fpw
    integer,dimension(nprocs) :: strider
    integer :: s

    strider(1) = 0
    do s=2,nprocs
       strider(s) = ptsinproc(s-1) + strider(s-1)
    end do

    call MPI_BARRIER (MPI_COMM_WORLD,ierr)

    call MPI_GATHERV(xp_loc,np_loc,MPI_DOUBLE_PRECISION,xp_pt &
         ,ptsinproc,strider,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call MPI_GATHERV(yp_loc,np_loc,MPI_DOUBLE_PRECISION,yp_pt &
         ,ptsinproc,strider,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call MPI_GATHERV(zp_loc,np_loc,MPI_DOUBLE_PRECISION,zp_pt &
         ,ptsinproc,strider,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)

    call MPI_GATHERV(uop_loc,np_loc,MPI_DOUBLE_PRECISION,uop_pt &
         ,ptsinproc,strider,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call MPI_GATHERV(vop_loc,np_loc,MPI_DOUBLE_PRECISION,vop_pt &
         ,ptsinproc,strider,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call MPI_GATHERV(wop_loc,np_loc,MPI_DOUBLE_PRECISION,wop_pt &
         ,ptsinproc,strider,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)

    call MPI_GATHERV(Fpu,np_loc,MPI_DOUBLE_PRECISION,Fu &
         ,ptsinproc,strider,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call MPI_GATHERV(Fpv,np_loc,MPI_DOUBLE_PRECISION,Fv &
         ,ptsinproc,strider,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call MPI_GATHERV(Fpw,np_loc,MPI_DOUBLE_PRECISION,Fw &
         ,ptsinproc,strider,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call MPI_GATHERV(dp_loc,np_loc,MPI_DOUBLE_PRECISION,dp_pt &
         ,ptsinproc,strider,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call MPI_GATHERV(rhop_loc,np_loc,MPI_DOUBLE_PRECISION,rho_pt &
         ,ptsinproc,strider,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)

    if (np_loc>0) then
       deallocate (xp_loc,yp_loc,zp_loc)
       deallocate (uop_loc,vop_loc,wop_loc)
       deallocate (Fpu,Fpv,Fpw)
       deallocate (dp_loc,rhop_loc)
    end if

  end subroutine final_LPT

  !######################################################################!
  subroutine stencil_1d(order, m, n, nmax, icell, istag, cs, ce, ss, se)
    !  One axis of the interpolation/spreading "ball": index limits for the
    !  cell-centred nodes (cs:ce) and the staggered nodes (ss:se).
    !  Reproduces the original iballs_*/iballe_* logic exactly.
    !######################################################################!
    integer, intent(in)  :: order, m, n, nmax, icell, istag
    integer, intent(out) :: cs, ce, ss, se
    !$omp declare target

    if (order == 3 .or. order == 6) then
       if (istag == icell) then            ! particle in upper half of the cell
          cs = icell - n;    ce = icell + m*n
          ss = istag - n;    se = istag + m*n
       else
          cs = icell - m*n;  ce = icell + n
          ss = istag - m*n;  se = istag + n
       end if
    else
       cs = icell - m*n;  ce = icell + m*n
       ss = istag - m*n;  se = istag + m*n
    end if

    cs = max(cs, 1);  ce = min(ce, nmax)
    ss = max(ss, 1);  se = min(se, nmax)

  end subroutine stencil_1d

end module multiflow3d_LPT
