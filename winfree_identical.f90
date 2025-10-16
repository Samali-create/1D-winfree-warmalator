implicit none
integer,parameter:: nt=1*(10**5),n=1000,tr=int(0.95*nt),nk=1
real,parameter:: pi=acos(-1.0),pi2=2.0*pi
complex,parameter::ii=(0,1)
integer:: i,j,mm,i1,j1,k1,cpu_time
real:: theta(n),theta0(n),x(n),x0(n),kx1(n),kx2(n),kt1(n),kt2(n),jj,kk,t,h,splus,smin,sp,sm,&
phiplus,phimin,psi,rk1,rk2,rk3,rk4,sumr1,sumr2,sumr3,sumr4,phip,phim,v(n),omega(n),a,b,gamma,&
dot_theta(n),f,mean_vel,vel,velocity(nk,nt)
complex:: z1,z2,r1,r2,r3,r4
 
call srand(cpu_time)

open(10,file='x_j=-0.5,k=-0.5.txt')
open(20,file='theta_j=-0.5,k=-0.5.txt')
!open(60,file='velocity_mixed,n=200.txt')
!open(11,file='x_init.txt')
!open(12,file='theta_init.txt')


do i1=1,1!!41,50
	!print*, i1
	jj=-0.5!-1.0+i1*0.04
	do j1=1,1!!0,50
	kk=-0.5!-1.0+j1*0.04s
	
	velocity=0.0
	do k1=1,nk
	print*, k1
	
	t=0.0;h=0.1
	gamma=0.0
	a=1-gamma
	b=1+gamma
	
	!call generate_gaussian_theta(n, 0.0, 1.0, x0)
	!call generate_gaussian_theta(n, 0.0, 1.0, theta0)
	!write(11,*)x0
	!write(12,*)theta0
	do i=1,n
		x0(i)=pi2*rand()
		theta0(i)=pi2*rand()
		v=0.0!!(b-a)*rand()+a!!!tan(pi*(rand()-0.5))
		omega=0.0!!(b-a)*rand()+a!!!tan(pi*(rand()-0.5))
	enddo					

	sp=0.0;sm=0.0;sumr1=0.0;sumr2=0.0;sumr3=0.0;sumr4=0.0;phip=0.0;phim=0.0
	mean_vel=0.0
	do mm=1,nt 
	print*, mm
	
	x0=modulo(x0,pi2)
	theta0=modulo(theta0,pi2)
	z1=sum(exp(ii*(x0+theta0)))/n
	z2=sum(exp(ii*(x0-theta0)))/n
	phiplus=atan2(imag(z1),real(z1))
	phimin=atan2(imag(z2),real(z2))
	splus=cabs(z1)
	smin=cabs(z2)
	r1=sum(exp(ii*x0))/n
	rk1=cabs(r1)
	psi=atan2(imag(r1),real(r1))
	r2=sum(exp(ii*theta0))/n
	rk2=cabs(r2)
	r3=sum(exp(2.0*ii*x0))/n
	rk3=cabs(r3)
	r4=sum(exp(2.0*ii*theta0))/n
	rk4=cabs(r4)
  
  	if(mm.gt.tr)then
		sp=sp+max(splus,smin)
		sm=sm+min(splus,smin)
		sumr1=sumr1+rk1
		sumr2=sumr2+rk2
		sumr3=sumr3+rk3
		sumr4=sumr4+rk4
		phip=phip+phiplus
		phim=phim+phimin
	endif
	
	kx1= v+(jj/2.0)*(splus*sin(phiplus-(x0+theta0))+smin*sin(phimin-(x0-theta0)))
	kt1= omega-(kk/2.0)*rk1*(sin(psi-(x0-theta0))-sin(psi-(x0+theta0)))-&
		& (kk/4.0)*(splus*(sin(phiplus-(x0-theta0))-sin(phiplus-(x0+theta0)))+&
		& smin*(sin(phimin-(x0-theta0))-sin(phimin-(x0+theta0))))
	x=x0+h*kx1
	theta=theta0+h*kt1
	
  z1=sum(exp(ii*(x+theta)))/n
  z2=sum(exp(ii*(x-theta)))/n
  phiplus=atan2(imag(z1),real(z1))
  phimin=atan2(imag(z2),real(z2))
  splus=cabs(z1)
  smin=cabs(z2)
  r1=sum(exp(ii*x))/n
  rk1=cabs(r1)
  psi=atan2(imag(r1),real(r1))
  r2=sum(exp(ii*theta))/n
  rk2=cabs(r2)
  r3=sum(exp(2.0*ii*x))/n
  rk3=cabs(r3)
  r4=sum(exp(2.0*ii*theta))/n
  rk4=cabs(r4)

	kx2= v+(jj/2.0)*(splus*sin(phiplus-(x+theta))+smin*sin(phimin-(x-theta)))
	kt2= omega-(kk/2.0)*(rk1*(sin(psi-(x-theta))-sin(psi-(x+theta))))-&
		& (kk/4.0)*(splus*(sin(phiplus-(x-theta))-sin(phiplus-(x+theta)))+&
		& smin*(sin(phimin-(x-theta))-sin(phimin-(x+theta))))
	
	x0=x0+h*0.5*(kx1+kx2)
	theta0=theta0+h*0.5*(kt1+kt2)
	
	t=t+h
			
		write(10,*) x0 
		write(20,*) theta0
	if(mm.gt.tr)then
		vel=0.0
		do i=1,n
			vel=vel+sqrt((0.5*(kx1(i)+kx2(i)))**2.0+(0.5*(kt1(i)+kt2(i)))**2.0)
		enddo
		mean_vel=mean_vel+vel/n
	endif
	!write(50,*) t, vel/n
	!velocity(k1,mm)=vel/n
	
	enddo !!!time
	
	enddo !!realization
	!write(600,*) jj,kk,mean_vel/(nt-tr)!!,sumr1/(nt-tr),sumr2/(nt-tr),sumr3/(nt-tr),sumr4/(nt-tr)
	!do i=1,nt
	!	write(60,*) sum(velocity(:,i))/nk
	!end do
	write(*,*) jj,kk,sp/(nt-tr),sm/(nt-tr),sumr1/(nt-tr),sumr2/(nt-tr),sumr3/(nt-tr),sumr4/(nt-tr),mean_vel/(nt-tr)
	enddo !!kk
	enddo !!! jj

contains
subroutine generate_gaussian_theta(N, mean, sigma, theta)
  implicit none
  integer, intent(in) :: N
  real, intent(in) :: mean, sigma
  real, intent(out) :: theta(N)

  real :: pi
  real :: u1, u2, z1
  integer :: count

  pi = 4.0d0 * atan(1.0d0)
  call random_seed()

  count = 0
  do while (count < N)
    call random_number(u1)
    call random_number(u2)

    ! Box-Muller transform for standard normal
    z1 = sqrt(-2.0d0 * log(u1)) * cos(2.0d0 * pi * u2)

    ! Scale and shift
    z1 = mean + sigma * z1

    ! Accept if in [-pi, pi]
    if (z1 >= -pi .and. z1 <= pi) then
      count = count + 1
      theta(count) = z1
    end if
  end do
end subroutine generate_gaussian_theta

end program