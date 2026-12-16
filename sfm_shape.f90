!*************************************************************************
!
! sfm_shape
!
! Superformula particle geometry for mom3d-dielectric:
!   x = s R1(theta) cos(theta) R2(phi) cos(phi)
!   y = s R1(theta) sin(theta) R2(phi) cos(phi)
!   z = s zscale R2(phi) sin(phi)
! with R(u) = ( |cos(m u/4)/a|^nb + |sin(m u/4)/b|^nc )^(-1/na), normalised so
! that max R1 = 1 (s = particle_size is then the tip radius).
!
! sfm_grid_node_xyz builds node coordinates with the same topology as
! Burkardt's sphere_grid_t3 (south pole, nelemy-1 rings of nelemx nodes, north
! pole), but places the rings and the nodes within a ring at equal arc length
! along the surface, using the same idea as ptcloud.f90.
!
!*************************************************************************
module sfm_shape
  implicit none
  integer, parameter, private :: dp = kind(1.0d0)

  ! Shape parameters: five-armed star, ellipsoidal profile through the thickness
  real(dp) :: m1 = 5.0d0, n1 = 3.0d0, n2 = 6.0d0, n3 = 6.0d0, a1 = 1.0d0, b1 = 1.0d0
  real(dp) :: m2 = 4.0d0, n4 = 2.0d0, n5 = 2.0d0, n6 = 2.0d0, c2 = 1.0d0, d2 = 1.0d0
  real(dp) :: zscale = 0.4d0          ! half-thickness / tip radius
  real(dp) :: R1max = 1.0d0           ! set by sfm_init

contains

  pure function superR(u, m, na, nb, nc, a, b) result(R)
    real(dp), intent(in) :: u, m, na, nb, nc, a, b
    real(dp) :: R
    R = (abs(cos(m*u/4.0d0)/a)**nb + abs(sin(m*u/4.0d0)/b)**nc)**(-1.0d0/na)
  end function superR

  subroutine sfm_init()
    integer :: i
    real(dp) :: t, pi
    pi = 4.0d0*atan(1.0d0)
    R1max = 0.0d0
    do i = 0, 100000
       t = 2.0d0*pi*i/100000.0d0
       R1max = max(R1max, superR(t, m1, n1, n2, n3, a1, b1))
    end do
  end subroutine sfm_init

  ! Normalised in-plane radius R1(theta)/max(R1); the particle outline in the z = 0 plane
  function sfm_R1(theta) result(R)
    real(dp), intent(in) :: theta
    real(dp) :: R
    R = superR(theta, m1, n1, n2, n3, a1, b1)/R1max
  end function sfm_R1

  function sfm_R2(phi) result(R)
    real(dp), intent(in) :: phi
    real(dp) :: R
    R = superR(phi, m2, n4, n5, n6, c2, d2)
  end function sfm_R2

  function sfm_point(theta, phi) result(x)
    real(dp), intent(in) :: theta, phi
    real(dp) :: x(3), r1, r2
    r1 = sfm_R1(theta); r2 = sfm_R2(phi)
    x = (/ r1*cos(theta)*r2*cos(phi), r1*sin(theta)*r2*cos(phi), zscale*r2*sin(phi) /)
  end function sfm_point

  ! Values u(1:n) in [u0,u1) (periodic) or (u0,u1) (open) at equal arc length of curve(u)
  subroutine equal_arc(n, u0, u1, periodic, kind_, u)
    integer, intent(in) :: n, kind_          ! kind_=1: equator curve in theta; 2: meridian in phi
    real(dp), intent(in) :: u0, u1
    logical, intent(in) :: periodic
    real(dp), intent(out) :: u(n)
    integer, parameter :: M = 200000
    real(dp) :: s(0:M), uu, x(3), xold(3), target, L
    integer :: i, j
    s(0) = 0.0d0
    xold = curve(u0)
    do i = 1, M
       uu = u0 + (u1-u0)*i/real(M,dp)
       x = curve(uu)
       s(i) = s(i-1) + sqrt(sum((x-xold)**2))
       xold = x
    end do
    L = s(M)
    j = 0
    do i = 1, n
       if (periodic) then
          target = L*(i-1)/real(n,dp)
       else
          target = L*i/real(n+1,dp)
       end if
       do while (s(j+1) < target)
          j = j + 1
       end do
       u(i) = u0 + (u1-u0)*(j + (target-s(j))/max(s(j+1)-s(j),1.0d-300))/real(M,dp)
    end do
  contains
    function curve(v) result(p)
      real(dp), intent(in) :: v
      real(dp) :: p(3)
      if (kind_ == 1) then
         p = sfm_point(v, 0.0d0)
      else
         p = (/ sfm_R2(v)*cos(v), 0.0d0, zscale*sfm_R2(v)*sin(v) /)
      end if
    end function curve
  end subroutine equal_arc

  subroutine sfm_grid_node_xyz(nelemx, nelemy, node_xyz)
    integer, intent(in) :: nelemx, nelemy
    real(dp), intent(out) :: node_xyz(3, nelemx*(nelemy-1)+2)
    real(dp) :: th(nelemx), lat(nelemy-1), pi
    integer :: i, r, node
    pi = 4.0d0*atan(1.0d0)
    call sfm_init()
    call equal_arc(nelemx, 0.0d0, 2.0d0*pi, .true., 1, th)
    call equal_arc(nelemy-1, -pi/2.0d0, pi/2.0d0, .false., 2, lat)
    node = 1
    node_xyz(:,node) = sfm_point(0.0d0, -pi/2.0d0)
    do r = 1, nelemy-1              ! south to north, as in sphere_grid_t3_node_xyz
       do i = 1, nelemx
          node = node + 1
          node_xyz(:,node) = sfm_point(th(i), lat(r))
       end do
    end do
    node = node + 1
    node_xyz(:,node) = sfm_point(0.0d0, pi/2.0d0)
  end subroutine sfm_grid_node_xyz

end module sfm_shape
