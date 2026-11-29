!> Interpolate a static global magnetic field in spherical coordinates.
module off_reader
  use iso_fortran_env, only: int32, int64, real64
  use, intrinsic :: ieee_arithmetic
  implicit none
  real(real64), allocatable :: field(:,:,:,:), rr(:), tt(:), pp(:)
contains

  subroutine read_off()
    integer :: u
    integer(int64) :: nbytes
    integer(int32) :: n(4)
    open(newunit=u,file='off.bin',access='stream',form='unformatted',status='old')
    read(u) n
    if(n(1)/=3.or.any(n(2:4)<2)) error stop 'Invalid OFF shape'
    inquire(unit=u,size=nbytes)
    if(nbytes/=16_int64+8_int64*product(int(n,int64))) error stop 'OFF byte count'
    allocate(field(n(1),n(2),n(3),n(4)),rr(n(2)),tt(n(3)),pp(n(4)))
    read(u) field
    close(u)
    open(newunit=u,file='coords.bin',access='stream',form='unformatted',status='old')
    inquire(unit=u,size=nbytes)
    if(nbytes/=8_int64*sum(int(n(2:4),int64))) error stop 'Coordinate byte count'
    read(u) rr,tt,pp
    close(u)
    if(any(.not.ieee_is_finite(rr)).or.any(.not.ieee_is_finite(tt)).or. &
       any(.not.ieee_is_finite(pp))) then
      error stop 'Nonfinite coordinates'
    end if
    if(any(.not.ieee_is_finite(field))) error stop 'Nonfinite OFF'
    if(any(rr(2:)<=rr(:size(rr)-1)).or.any(tt(2:)<=tt(:size(tt)-1)).or.&
       any(pp(2:)<=pp(:size(pp)-1))) then
      error stop 'Unordered coordinates'
    end if
  end subroutine read_off

  integer function bracket(a,x) result(i)
    real(real64), intent(in) :: a(:),x
    integer :: lo,hi,mid
    lo=1; hi=size(a)
    do while(hi-lo>1)
      mid=(hi+lo)/2
      if(a(mid)>x) then
        hi=mid
      else
        lo=mid
      end if
    end do
    i=lo
  end function bracket

  subroutine sample_off(r,t,p,b)
    real(real64), intent(in) :: r,t,p
    real(real64), intent(out) :: b(3)
    real(real64) :: ft,fr,fp,ph,twopi,th,sgn,v(3,2),q(3),a,z
    integer :: ir,it,ip,ip2,j,k,jj,n
    twopi=8d0*atan(1d0); th=modulo(t,twopi); ph=p; sgn=1d0
    if(th>twopi/2) then
      th=twopi-th; ph=ph+twopi/2; sgn=-1d0
    end if
    ir=bracket(rr,r); fr=(r-rr(ir))/(rr(ir+1)-rr(ir))
    n=size(tt); it=bracket(tt,th)
    if(th<tt(1)) it=0
    if(th>tt(n)) it=n
    a=tt(max(1,min(n,it))); z=tt(max(1,min(n,it+1)))
    if(it==0) a=-tt(1)
    if(it==n) z=twopi-tt(n)
    ft=(th-a)/(z-a)
    do j=1,2
      jj=it+j-1
      ph=modulo(p+merge(twopi/2,0d0,sgn<0d0)+merge(twopi/2,0d0,jj==0.or.jj==n+1)-pp(1),twopi)+pp(1)
      ip=bracket(pp,ph); ip2=ip+1
      if(ph>=pp(size(pp))) then
        ip=size(pp); ip2=1
        fp=(ph-pp(ip))/(pp(1)+twopi-pp(ip))
      else
        fp=(ph-pp(ip))/(pp(ip2)-pp(ip))
      end if
      k=max(1,min(n,jj))
      q=(1-fr)*((1-fp)*field(:,ir,k,ip)+fp*field(:,ir,k,ip2)) &
         +fr*((1-fp)*field(:,ir+1,k,ip)+fp*field(:,ir+1,k,ip2))
      if(jj==0.or.jj==n+1) q(2:3)=-q(2:3)
      v(:,j)=q
    end do
    b=(1-ft)*v(:,1)+ft*v(:,2); b(2:3)=sgn*b(2:3)
  end subroutine sample_off

end module off_reader

module mod_usr
  use mod_mf
  use off_reader
  implicit none
contains

  subroutine usr_init()
    use mod_global_parameters

    unit_length        = 6.955d10
    unit_numberdensity = 1d9
    unit_temperature   = 1d6
    unit_density       = 1.4d0*1.67262d-24*unit_numberdensity
    unit_pressure      = 2.3d0*unit_numberdensity*1.3806d-16*unit_temperature
    unit_magneticfield = sqrt(4*dpi*unit_pressure)
    unit_velocity      = unit_magneticfield/sqrt(4*dpi*unit_density)
    unit_time          = unit_length/unit_velocity

    usr_set_parameters      => initglobal
    usr_init_one_grid       => initgrid
    usr_special_bc          => specialbound
    usr_get_dt              => mf_diffusion_dt

    call set_coordinate_system('spherical')
    call mf_activate()

  end subroutine usr_init

  subroutine initglobal()
    use mod_global_parameters
    call read_off()
    field=field/unit_magneticfield
  end subroutine initglobal

  subroutine initgrid(ixI^L,ixO^L,w,x)
    use mod_global_parameters
    integer, intent(in) ::  ixI^L,ixO^L
    double precision,intent(in):: x(ixI^S,1:ndim)
    double precision,intent(inout)::w(ixI^S,1:nw)
    integer :: ix^D
    double precision::b(3)
    {do ix^DB=ixOmin^DB,ixOmax^DB\}
      call sample_off(x(ix^D,1),x(ix^D,2),x(ix^D,3),b)
      w(ix^D,mag(:))=b
    {end do\}
    w(ixO^S,mom(:))=0d0
  end subroutine initgrid

  subroutine specialbound(qdt,qt,ixI^L,ixO^L,iB,w,x)
    use mod_global_parameters
    integer, intent(in) :: ixI^L,ixO^L,iB
    double precision,intent(in)::qdt,qt,x(ixI^S,1:ndim)
    double precision,intent(inout)::w(ixI^S,1:nw)
    integer :: ix1,k
    select case(iB)
    case(1)
      ! Fixed initial-field continuation anchors the lower radial surface.
      call initgrid(ixI^L,ixO^L,w,x)
    case(2)
      k=ixOmin1-1
      do ix1=ixOmin1,ixOmax1
        w(ix1^%1ixO^S,mag(1))=w(k^%1ixO^S,mag(1))*(x(k^%1ixO^S,1)/x(ix1^%1ixO^S,1))**2
      end do
      w(ixO^S,mag(2:3))=0d0
      w(ixO^S,mom(:))=0d0
    end select
  end subroutine specialbound

  ! MF diffusion limit for this zero-resistivity case.
  subroutine mf_diffusion_dt(w,ixI^L,ixO^L,dtnew,dx^D,x)
    use mod_global_parameters
    integer, intent(in) :: ixI^L,ixO^L
    double precision,intent(in)::w(ixI^S,1:nw),dx^D,x(ixI^S,1:ndim)
    double precision,intent(inout)::dtnew
    double precision :: rate(ixO^S)

    rate(ixO^S)=sum(1d0/block%ds(ixO^S,1:ndim)**2,dim=ndim+1)
    dtnew=min(dtnew,0.2d0*mf_nu/maxval(rate(ixO^S)))
  end subroutine mf_diffusion_dt

end module mod_usr
