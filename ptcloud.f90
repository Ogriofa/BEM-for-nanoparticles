!*************************************************************************
!
! ptcloud
!
! Generates a set of points and their outward-pointing unit normal
! vectors on a parametric surface defined by Gielis' 3D superformula.
! Points are sampled so that neighbouring points are roughly a fixed
! arc length apart, which concentrates samples where the surface bends.
!
! Surface (theta = longitude in [-pi, pi], phi = latitude in [-pi/2, pi/2]):
!   x = R1(theta) cos(theta) R2(phi) cos(phi)
!   y = R1(theta) sin(theta) R2(phi) cos(phi)
!   z = R2(phi) sin(phi)
! with the superformula
!   R(u) = ( |cos(m u/4)/a|^nb + |sin(m u/4)/b|^nc )^(-1/na)
! Parameters a,b,m1,n1-n3 belong to R1; parameters c,d,m2,n4-n6 to R2.
!
! The derivation of the normals and step sizes is in
! gielis-superformula-point-cloud.pdf.
!
!*************************************************************************

module superformula
  implicit none
  integer, parameter :: dp = kind(1.0d0)
contains

  ! Gielis superformula radius R(u)
  pure function superR(u, m, na, nb, nc, a, b) result(R)
    real(dp), intent(in) :: u, m, na, nb, nc, a, b
    real(dp) :: R
    R = (abs(cos(m*u/4.0_dp)/a)**nb + abs(sin(m*u/4.0_dp)/b)**nc)**(-1.0_dp/na)
  end function superR

  ! Derivative dR/du. Singular where cos(m u/4) = 0 or sin(m u/4) = 0,
  ! i.e. at multiples of 2*pi/m; callers keep u away from those points.
  pure function dsuperR(u, m, na, nb, nc, a, b) result(dR)
    real(dp), intent(in) :: u, m, na, nb, nc, a, b
    real(dp) :: dR, cs, sn, f
    cs = cos(m*u/4.0_dp)
    sn = sin(m*u/4.0_dp)
    f  = abs(cs/a)**nb + abs(sn/b)**nc
    dR = (1.0_dp/na) * f**(-1.0_dp/na - 1.0_dp) * (m/4.0_dp) &
         * ( nb*abs(cs/a)**nb*sn/cs - nc*abs(sn/b)**nc*cs/sn )
  end function dsuperR

  ! Nudges u away from the singular points of dsuperR (multiples of 2*pi/m)
  pure function avoidSingular(u, m, eps, dir) result(v)
    real(dp), intent(in) :: u, m, eps, dir
    real(dp) :: v, period
    period = 8.0_dp*atan(1.0_dp)/m          ! 2*pi/m
    v = u
    if (abs(u - period*anint(u/period)) < eps) v = u + dir*eps
  end function avoidSingular

end module superformula


program ptcloud
  use superformula
  implicit none

  integer, parameter :: numAngle = 10000   ! at most numAngle values of theta and of phi

  ! Superformula parameters (determine the 3D surface)
  !****************************************************************************************************
  real(dp), parameter :: m1 = 5.0_dp
  real(dp), parameter :: m2 = 1.0_dp
  real(dp), parameter :: n1 = 0.1_dp
  real(dp), parameter :: n2 = 1.7_dp
  real(dp), parameter :: n3 = 1.7_dp
  real(dp), parameter :: n4 = 0.3_dp
  real(dp), parameter :: n5 = 0.5_dp
  real(dp), parameter :: n6 = 0.5_dp
  real(dp), parameter :: a = 1.0_dp
  real(dp), parameter :: b = 1.0_dp
  real(dp), parameter :: c = 1.0_dp
  real(dp), parameter :: d = 1.0_dp
  !****************************************************************************************************

  real(dp), parameter :: epsilon_ = 0.01_dp  ! offset that keeps angles off singular points
  real(dp), parameter :: S_theta = 0.094_dp  ! target arc length between points; smaller => more points
  real(dp), parameter :: S_phi   = 0.094_dp

  real(dp) :: theta(numAngle), phi(numAngle)
  real(dp) :: pi, A_, R1, dR1, R2, dR2, delta_theta, delta_phi
  real(dp), allocatable :: ptCld_xyz(:,:), nVec_xyz(:,:)
  integer :: i, p, l, k, t, npts

  pi = 4.0_dp*atan(1.0_dp)

  ! R2 near the equator: used to scale the step in theta
  A_ = superR(epsilon_, m2, n4, n5, n6, c, d)

  !---------------- theta in (0, pi): stored in theta(1:p) ----------------
  p = 1
  theta(1) = epsilon_
  do i = 1, numAngle - 1
     R1  = superR (theta(i), m1, n1, n2, n3, a, b)
     dR1 = dsuperR(theta(i), m1, n1, n2, n3, a, b)
     call deltaTheta(delta_theta, R1, dR1, A_, S_theta)
     theta(i+1) = avoidSingular(theta(i) + delta_theta, m1, epsilon_, 1.0_dp)
     if (theta(i+1) >= pi) exit
     p = p + 1
  end do

  !---------------- theta in (-pi, 0): stored in theta(p+1:p+l) ----------------
  l = 1
  theta(p+1) = -epsilon_
  do i = p+1, numAngle - 1
     R1  = superR (theta(i), m1, n1, n2, n3, a, b)
     dR1 = dsuperR(theta(i), m1, n1, n2, n3, a, b)
     call deltaTheta(delta_theta, R1, dR1, A_, S_theta)
     theta(i+1) = avoidSingular(theta(i) - delta_theta, m1, epsilon_, -1.0_dp)
     if (theta(i+1) <= -pi) exit
     l = l + 1
  end do

  ! The step in phi uses R1 at the first longitude, theta(1)
  R1 = superR(theta(1), m1, n1, n2, n3, a, b)

  !---------------- phi in (0, pi/2): stored in phi(1:k) ----------------
  k = 1
  phi(1) = epsilon_
  do i = 1, numAngle - 1
     R2  = superR (phi(i), m2, n4, n5, n6, c, d)
     dR2 = dsuperR(phi(i), m2, n4, n5, n6, c, d)
     call deltaPhi(delta_phi, R2, dR2, R1, S_phi, phi(i))
     phi(i+1) = avoidSingular(phi(i) + delta_phi, m2, epsilon_, 1.0_dp)
     if (phi(i+1) >= pi/2.0_dp) exit
     k = k + 1
  end do

  !---------------- phi in (-pi/2, 0): stored in phi(k+1:k+t) ----------------
  t = 1
  phi(k+1) = -epsilon_
  do i = k+1, numAngle - 1
     R2  = superR (phi(i), m2, n4, n5, n6, c, d)
     dR2 = dsuperR(phi(i), m2, n4, n5, n6, c, d)
     call deltaPhi(delta_phi, R2, dR2, R1, S_phi, phi(i))
     phi(i+1) = avoidSingular(phi(i) - delta_phi, m2, epsilon_, -1.0_dp)
     if (phi(i+1) <= -pi/2.0_dp) exit
     t = t + 1
  end do

  npts = (p+l)*(k+t)
  allocate(ptCld_xyz(3,npts), nVec_xyz(3,npts))

  call cldGen(ptCld_xyz, nVec_xyz, theta, phi, p+l, k+t, m1, m2, n1, n2, n3, n4, n5, n6, a, b, c, d)
  call writeClds(ptCld_xyz, nVec_xyz, npts)

  write(*,'(a,i0,a,i0,a,i0,a)') 'Wrote ', npts, ' points (', p+l, ' longitudes x ', k+t, ' latitudes)'

contains

  ! First-order step in theta so that |dx/dtheta| * delta_theta = S.
  ! |dx/dtheta| = R2 cos(phi) sqrt(R1'^2 + R1^2), evaluated near the equator (R2 cos(phi) ~ A_).
  ! For surfaces with high curvature, higher-order steps may be needed near singular points.
  subroutine deltaTheta(delta_theta, R1, dR1, A_, S)
    real(dp), intent(in)  :: R1, dR1, A_, S
    real(dp), intent(out) :: delta_theta
    delta_theta = S/(A_*sqrt(dR1**2 + R1**2))
  end subroutine deltaTheta

  ! First-order step in phi so that |dx/dphi| * delta_phi = S, with
  ! |dx/dphi| = sqrt( R1^2 (R2' cos(phi) - R2 sin(phi))^2 + (R2' sin(phi) + R2 cos(phi))^2 ).
  subroutine deltaPhi(delta_phi, R2, dR2, R1, S, phi)
    real(dp), intent(in)  :: R2, dR2, R1, S, phi
    real(dp), intent(out) :: delta_phi
    delta_phi = S/sqrt( R1**2*(dR2*cos(phi) - R2*sin(phi))**2 + (dR2*sin(phi) + R2*cos(phi))**2 )
  end subroutine deltaPhi

  ! Points on the surface and outward unit normals n = x_theta cross x_phi
  subroutine cldGen(ptCld_xyz, nVec_xyz, theta, phi, nth, nph, m1, m2, n1, n2, n3, n4, n5, n6, a, b, c, d)
    integer,  intent(in)  :: nth, nph
    real(dp), intent(in)  :: theta(:), phi(:)
    real(dp), intent(in)  :: m1, m2, n1, n2, n3, n4, n5, n6, a, b, c, d
    real(dp), intent(out) :: ptCld_xyz(:,:), nVec_xyz(:,:)
    real(dp) :: R1, dR1, R2, dR2, g, dg, dh
    integer  :: i, j, h

    h = 0
    do i = 1, nth
       R1  = superR (theta(i), m1, n1, n2, n3, a, b)
       dR1 = dsuperR(theta(i), m1, n1, n2, n3, a, b)
       do j = 1, nph
          R2  = superR (phi(j), m2, n4, n5, n6, c, d)
          dR2 = dsuperR(phi(j), m2, n4, n5, n6, c, d)
          h = h + 1

          g  = R2*cos(phi(j))                     ! distance factor in the xy-plane
          dg = dR2*cos(phi(j)) - R2*sin(phi(j))   ! d(g)/d(phi)
          dh = dR2*sin(phi(j)) + R2*cos(phi(j))   ! d(z)/d(phi)

          ptCld_xyz(1,h) = R1*cos(theta(i))*g
          ptCld_xyz(2,h) = R1*sin(theta(i))*g
          ptCld_xyz(3,h) = R2*sin(phi(j))

          nVec_xyz(1,h) =  g*(dR1*sin(theta(i)) + R1*cos(theta(i)))*dh
          nVec_xyz(2,h) = -g*(dR1*cos(theta(i)) - R1*sin(theta(i)))*dh
          nVec_xyz(3,h) = -g*R1**2*dg

          nVec_xyz(:,h) = nVec_xyz(:,h)/norm2(nVec_xyz(:,h))
       end do
    end do
  end subroutine cldGen

  ! Writes points and normals to files
  subroutine writeClds(ptCld_xyz, nVec_xyz, npts)
    integer,  intent(in) :: npts
    real(dp), intent(in) :: ptCld_xyz(3,npts), nVec_xyz(3,npts)
    integer :: i

    open(25, file='ptcldx.txt')
    open(27, file='ptcldy.txt')
    open(28, file='ptcldz.txt')
    open(29, file='ptcld.txt')
    open(26, file='norm_ptcld.txt')
    do i = 1, npts
       write(25,*) ptCld_xyz(1,i)
       write(27,*) ptCld_xyz(2,i)
       write(28,*) ptCld_xyz(3,i)
       write(26,*) nVec_xyz(1,i), nVec_xyz(2,i), nVec_xyz(3,i), i
       write(29,*) ptCld_xyz(1,i), ptCld_xyz(2,i), ptCld_xyz(3,i), i
    end do
    close(25); close(26); close(27); close(28); close(29)
  end subroutine writeClds

end program ptcloud
