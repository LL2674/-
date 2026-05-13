	subroutine wigner_gauss(r,k,theta,f)
c    A subroutine to calculate the wigner density of 2-body gaussian wave function
c      writen by Wu Tian-Chen on **/**/**
	use abcd
	real*8 :: r,k,theta,f,f1,f2
	integer*4 :: i1,i2,j2
	
	f=0.0
	f1=0.0
	f2=0.0
	do i1=1,50
	f1=f1+an2b(i1)**2*exp(-2*vn2b(i1)*r**2-k**2/(2*vn2b(i1)))
	enddo
	do i2=2,50
	do j2=1,i2-1
	f2=f2+an2b(i2)*an2b(j2)*
     c  ((4*vn2b(i2)*vn2b(j2))/(vn2b(i2)+vn2b(j2))**2)**(0.75)*
     c  exp(-(4*vn2b(i2)*vn2b(j2))/(vn2b(i2)+vn2b(j2))*r**2)*
     c  exp(-(k**2)/(vn2b(i2)+vn2b(j2)))*
     c  cos(2*(vn2b(i2)-vn2b(j2))/(vn2b(i2)+vn2b(j2))*theta)
	enddo
	enddo
	f=8*f1+16*f2
	return
	end
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc	
	subroutine wigner_gauss_3b(ich,al,be,ga,del,
     c  r1,k1,r2,k2,r1r2,k1k2,r1k1,r1k2,r2k1,r2k2,f)
c    A subroutine to calculate the wigner density of 3-body gaussian wave function
c      writen by Wu Tian-Chen on **/**/**
	use abcd
	real*8 :: r1,k1,r2,k2
	real*8 :: r1r2,k1k2,r1k1,r1k2,r2k1,r2k2
	real*8 :: f,f1,f2,f3,ft,vnn
	real*8 :: a1,a2,a,c,d11,d12,d13,d21,d22,d23,d24
	real*8 :: al,be,ga,del
	integer*4 :: ich
	integer*4 :: i,j,m,n
	f=0.0
	f1=0.0
	f2=0.0
	f3=0.0

	num=0
	do i=1,10
	do j=1,10
	do m=1,10
	do n=1,10
	if((i.eq.j.and.m.eq.n).or.(i.eq.j.and.m.gt.n)
     c  .or.(i.gt.j.and.m.eq.n).or.(i.ne.j.and.m.gt.n))then

        a1=(vn3b(i)+vn3b(j))*be**2+(vn3b(m)+vn3b(n))*del**2
	a2=(vn3b(i)+vn3b(j))*al**2+(vn3b(m)+vn3b(n))*ga**2
	c=2*al*be*(vn3b(i)+vn3b(j))+2*ga*del*(vn3b(m)+vn3b(n))
	a=a2-c**2/(4*a1)
	d11=(-vn3b(i)+vn3b(j))*al*be+(-vn3b(m)+vn3b(n))*ga*del
	d12=(-vn3b(i)+vn3b(j))*be**2+(-vn3b(m)+vn3b(n))*del**2
	d13=-1.0
	d21=(-vn3b(i)+vn3b(j))*al**2+(-vn3b(m)+vn3b(n))*ga**2
     c  -(c*d11)/(2*a1)
	d22=d11-(c*d12)/(2*a1)
	d23=c/(2*a1)
	d24=-1.0
	vnn=(-(vn3b(i)+vn3b(j))*(al**2*r1**2+be**2*r2**2+2*al*be*r1r2)
     c  -(vn3b(m)+vn3b(n))*(ga**2*r1**2+del**2*r2**2+2*ga*del*r1r2))+
     c  ((d11**2*r1**2+d12**2*r2**2+2*d11*d12*r1r2)/a1
     c  -d13**2*k2**2/a1)+
     c  ((d21**2*r1**2+d22**2*r2**2+2*d21*d22*r1r2
     c  -d23**2*k2**2-d24**2*k1**2-2*d23*d24*k1k2)/a)
	
        ft=an3b(ich,i,m)*an3b(ich,j,n)*
     c  ((16*vn3b(i)*vn3b(j)*vn3b(m)*vn3b(n))/(a1*a)**2)**0.75*
     c  exp(vnn)*
     c  cos(2*((d13*(d11*r1k2+d12*r2k2))/a1+
     c  (d23*(d21*r1k2+d22*r2k2)+d24*(d21*r1k1+d22*r2k1))/a))

	if(i.eq.j.and.m.eq.n)then
	f1=f1+ft
	endif
	if(i.eq.j.and.m.gt.n)then
	f2=f2+ft
	endif
	if(i.gt.j.and.m.eq.n)then
	f2=f2+ft
	endif
	if(i.ne.j.and.m.gt.n)then
	f3=f3+ft
	endif
	endif
	    
	enddo
	enddo
	enddo
	enddo
	f=8**2*f1+2*8**2*(f2+f3)
	return
	end
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
	subroutine wigner_gauss_3b_cross(ch1,ch2,al,be,ga,del,
     c  aa,bb,cc,dd,
     c  r1,k1,r2,k2,r1r2,k1k2,r1k1,r1k2,r2k1,r2k2,f)
	use abcd
	real*8 :: al,be,ga,del
	real*8 :: aa,bb,cc,dd
	real*8 :: r1,k1,r2,k2
	real*8 :: r1r2,k1k2,r1k1,r1k2,r2k1,r2k2
	real*8 :: a1,a2,a,c,d11,d12,d13,d21,d22,d23,d24
	real*8 :: f,f1,f2,f3,f4,vnn
	integer*4 :: i,m,j,n,ch1,ch2,num
	
	f=0.0
	do i=1,10
	do m=1,10
	do j=1,10
	do n=1,10

	a1=vn3b(i)*be**2+vn3b(j)*bb**2+vn3b(m)*del**2+vn3b(n)*dd**2
	a2=vn3b(i)*al**2+vn3b(j)*aa**2+vn3b(m)*ga**2+vn3b(n)*cc**2
	c=vn3b(i)*2*al*be+vn3b(j)*2*aa*bb+vn3b(m)*2*ga*del
     c  +vn3b(n)*2*cc*dd
	a=a2-c**2/(4*a1)
	d11=-vn3b(i)*al*be+vn3b(j)*aa*bb-vn3b(m)*ga*del+vn3b(n)*cc*dd
	d12=-vn3b(i)*be**2+vn3b(j)*bb**2-vn3b(m)*del**2+vn3b(n)*dd**2
	d13=-1.0
	d21=(-vn3b(i)*al**2+vn3b(j)*aa**2-vn3b(m)*ga**2+vn3b(n)*cc**2)
     c  -c*d11/(2*a1)
	d22=d11-(c*d12)/(2*a1)
	d23=c/(2*a1)
	d24=-1.0	
	vnn=(-vn3b(i)*(al**2*r1**2+be**2*r2**2+2*al*be*r1r2)
     c  -vn3b(m)*(ga**2*r1**2+del**2*r2**2+2*ga*del*r1r2)
     c  -vn3b(j)*(aa**2*r1**2+bb**2*r2**2+2*aa*bb*r1r2)
     c  -vn3b(n)*(cc**2*r1**2+dd**2*r2**2+2*cc*dd*r1r2))
     c  +((d11**2*r1**2+d12**2*r2**2+2*d11*d12*r1r2)/a1
     c  -d13**2*k2**2/a1)
     c  +((d21**2*r1**2+d22**2*r2**2+2*d21*d22*r1r2
     c  -d23**2*k2**2-d24**2*k1**2-2*d23*d24*k1k2)/a)
	
	f1=exp(vnn)
	
c	if(f2.ge.huge(1.0))then
c	f1=0.0
c	endif

	f4=cos(2*((d13*(d11*r1k2+d12*r2k2))/a1+
     c  (d23*(d21*r1k2+d22*r2k2)+d24*(d21*r1k1+d22*r2k1))/a))
c       write(337,*) 'd=',vn3b(i),be,vn3b(m),del,vn3b(n),d12
c       write(337,*) 'cross=',r1,k1,r2,k2,r1r2,k1k2
c       write(337,*) 'f=',f1,f2,f3,f4
	fv=2*8**2*an3b(ch1,i,m)*an3b(ch2,j,n)
     c  *((16*vn3b(i)*vn3b(j)*vn3b(m)*vn3b(n))/(a1*a)**2)**0.75*f1*f4
c        write(337,*) 'fv=',fv
        f=f+fv
c       if(i.eq.10.and.j.eq.10.and.m.eq.1.and.n.eq.2)then
c        write(*,*)a1,a2,c,a,d11,d12,d13
c        write(*,*)d11,c,d21,d22,a
c        write(*,*)vnn
c	write(*,*)-vn3b(i)*al**2
c	write(*,*) vn3b(j)*aa**2
c	write(*,*) -vn3b(m)*ga**2
c	write(*,*) vn3b(n)*cc**2
c       write(*,*) -c*d11/(2*a1)
c       write(*,*) ' '
c        write(*,*)(d21**2*r1**2+d22**2*r2**2+2*d21*d22*r1r2)/a
c        write(*,*) r1,r2,r1r2,d21,d22,a
c        write(*,*)(-vn3b(i)*(al**2*r1**2+be**2*r2**2+2*al*be*r1r2)
c     c  -vn3b(m)*(ga**2*r1**2+del**2*r2**2+2*ga*del*r1r2)
c     c  -vn3b(j)*(aa**2*r1**2+bb**2*r2**2+2*aa*bb*r1r2)
c     c  -vn3b(n)*(cc**2*r1**2+dd**2*r2**2+2*cc*dd*r1r2))
c        endif
	enddo
	enddo
	enddo
	enddo

	return
	end
	
	
	
