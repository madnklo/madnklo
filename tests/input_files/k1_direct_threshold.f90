program k1_direct_threshold
  use, intrinsic :: ieee_arithmetic
  implicit none
  integer :: labels(6) = [1,2,3,3,4,5], pdgs(6) = 0
  real(8) :: born(0:3,5), p(0:3,6), xx(3), powers(2), jac
  real(8) :: v, root_v, f, transverse, gap, ymax, xi, ref, scale
  integer :: i
  common/cCSpow/powers

  xx = [0.375d0, nearest(1d0,-1d0), 0.25d0]
  do i=1,3
     v = 0.125d0
     if (i == 3) v = 2d0**(-60)
     powers = 1d0
     if (i == 2) powers(2) = 0.5d0
     f = 0.75d0
     root_v = sqrt(v)
     transverse = root_v*sqrt(f*(1-f))
     born(:,1) = [0.5d0,0.5d0,0d0,0d0]
     born(:,2) = [0.5d0,-0.5d0,0d0,0d0]
     born(:,3) = [(1-v)/2,0d0,0d0,(1-v)/2]
     born(:,4) = [(v*(1-f)+f)/2,transverse,0d0,(v*(1-f)-f)/2]
     born(:,5) = [(v*f+1-f)/2,-transverse,0d0,(v*f-(1-f))/2]
     call phase_space_K1(xx,3,4,5,6,1,p,born,6,pdgs,jac,labels)

     ymax = (1-root_v)**2
     gap = ymax*(1-xx(2))
     if (i == 2) gap = gap/(1+sqrt(xx(2)))
     scale = sqrt(gap*(4*root_v+gap))
     ref = ymax*powers(2)*xx(2)**(powers(2)-1)*scale / ((1-v)*16*acos(-1d0)**2)
     if (.not.ieee_is_finite(jac) .or. abs(jac/ref-1)>2d-13) stop 1
     if (.not.all(ieee_is_finite(p))) stop 2
     xi = root_v+(gap+scale)/2
     ! The Born light-cone components along the recoil axis scale by xi and 1/xi.
     if (abs(p(0,5)-(v*(1-f)/xi+f*xi)/2)>1d-14) stop 3
     if (maxval(abs(sum(p(:,3:6),dim=2)-sum(born(:,3:5),dim=2)))>1d-14) stop 4
  end do
  xx(2) = 1d0
  call phase_space_K1(xx,3,4,5,6,1,p,born,6,pdgs,jac,labels)
  if (jac /= 0d0) stop 5
end program
