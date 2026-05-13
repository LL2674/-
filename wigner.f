	subroutine dcpc2w(i1s,i2s,i2m,vwigner,isucc) !for DK and DstarK 
c       A Wigner 2-body coalescence model writen by Wu Tian-Chen on **/**/**
	use abcd
	IMPLICIT DOUBLE PRECISION(A-H, O-Z)
	IMPLICIT INTEGER(I-N)
	
        dimension ppn(8)
        
	isucc=0
	vwigner=0.0
	do ity=1,imnum
	if(abs(kp(i1s,2)).eq.kfu(ity))then
	ity1=ity
	endif
	if(abs(kp(i2s,2)).eq.kfu(ity))then
	ity2=ity
	endif
	enddo


	vx=vold(i1s,1)-vold(i2s,1)
	vy=vold(i1s,2)-vold(i2s,2)
	vz=vold(i1s,3)-vold(i2s,3)
	delr=sqrt(vx*vx+vy*vy+vz*vz)
c------------momentum of the new particle------
	ppn(1)=pold(i1s,1)+pold(i2s,1)
	ppn(2)=pold(i1s,2)+pold(i2s,2)
	ppn(3)=pold(i1s,3)+pold(i2s,3)
c------------energy------------
	e=pold(i1s,4)+pold(i2s,4)
c------------position of two-body system----------
	ppn(6)=0.5*(vold(i1s,1)+vold(i2s,1))
	ppn(7)=0.5*(vold(i1s,2)+vold(i2s,2))
	ppn(8)=0.5*(vold(i1s,3)+vold(i2s,3))
c--------invariant mass of two body system---------
	vimass=e*e-ppn(1)*ppn(1)-ppn(2)*ppn(2)-ppn(3)*ppn(3)
	uvmass2b=uvmass(ity1)+uvmass(ity2)
	vipp1=(1/uvmass2b)*(uvmass(ity2)*pold(i1s,1)
     c  -uvmass(ity1)*pold(i2s,1))
	vipp2=(1/uvmass2b)*(uvmass(ity2)*pold(i1s,2)
     c  -uvmass(ity1)*pold(i2s,2))
	vipp3=(1/uvmass2b)*(uvmass(ity2)*pold(i1s,3)
     c  -uvmass(ity1)*pold(i2s,3))
     
        vipp=sqrt(vipp1**2+vipp2**2+vipp3**2)
        vippw=vipp*5.06773


        ypar=0.5*dlog((e+ppn(3))/(e-ppn(3)))
        vpt=
     c  sqrt(ppn(1)*ppn(1)+ppn(2)*ppn(2))
        vppp=
     c  sqrt(ppn(1)*ppn(1)+ppn(2)*ppn(2)+ppn(3)*ppn(3))
	theta=(vipp1*vx+vipp2*vy+vipp3*vz)*5.06773
     
	call wigner_gauss(delr,vippw,theta,vwigner)
	write(123,*) i2m,ypar,vpt,vppp,vwigner

        if(vppp.gt.3.2)then
        isucc=1
        endif
        
	return
	end  
        
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc        
        subroutine dcpc3w(i1s,i2s,i3s,i3m,vwigner,isucc) !for DDbarK 
c       A Wigner 3-body coalescence model writen by Wu Tian-Chen on **/**/**
	use abcd 
	IMPLICIT DOUBLE PRECISION(A-H, O-Z)
	IMPLICIT INTEGER(I-N)
	dimension ppn(8)
	dimension v(3),pm(3) 
	dimension pr(3,3),vr(3,3)
	dimension pj(3,3,3),vj(3,3,3)
	dimension iindex(3),ity(3),isort(3)
	dimension delr1(3),delr2(3)
	dimension vippp1(3),vippp2(3)
	dimension r1r2(3),p1p2(3)
	dimension r1p1(3),r2p2(3),r1p2(3),r2p1(3)   

	isucc=0
	imnum=5
	vwigner=0.
	iindex(1)=i1s
	iindex(2)=i2s
	iindex(3)=i3s  
	irange=400 !to select K or D, change here in different system
	do ii=1,3
	if(abs(kp(iindex(ii),2)).lt.irange)then
	isort(1)=iindex(ii) !sort i1s,i2s,i3s in the order of K-D-Dbar, isort is the index i1s-i3s in different order
	exit
	endif
	enddo
	
	do ii=1,3
	if(abs(kp(iindex(ii),2)).gt.irange)then
	i_sign=kp(iindex(ii),2)/kp(isort(1),2)
	if(i_sign.gt.0)then
	isort(2)=iindex(ii)
	else
	isort(3)=iindex(ii)
	endif
	endif
	enddo
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
	do imeson=1,imnum
	do ii=1,3
	if(abs(kp(isort(ii),2)).eq.kfu(imeson))then
	ity(ii)=imeson !corresponding imeson index of isort()
c	write(*,*) ity(ii)
	endif
	enddo
	enddo 
        uvmass3b=uvmass(ity(1))+uvmass(ity(2))+uvmass(ity(3)) !total mass
        do idi=1,3
        v(idi)=(uvmass(ity(1))*vold(isort(1),idi)
     c  +uvmass(ity(2))*vold(isort(2),idi)
     c  +uvmass(ity(3))*vold(isort(3),idi))/uvmass3b !center of mass
        pm(idi)=(pold(isort(1),idi)+pold(isort(2),idi) !velocity of the three-body system
     c  +pold(isort(3),idi))/uvmass3b
        enddo
        
c        write(*,*) isort(1),isort(2),isort(3)
c        write(*,*) uvmass(ity(1)),uvmass(ity(2)),uvmass(ity(3))
c        write(*,*) ity(1),ity(2),ity(3)
c        write(*,*) kp(isort(1),2),kp(isort(2),2),kp(isort(3),2)
        
c        do ii=1,3  !pr,vr: coordinates of 3 particles (K-D-Dbar) in cluster rest frame
c        do idi=1,3
c        vr(ii,idi)=vold(isort(ii),idi)-v(idi)
c        pr(ii,idi)=pold(isort(ii),idi)-pm(idi)*uvmass(ity(ii))
c        enddo
c        enddo
        
        do ii=1,3  !pr,vr: coordinates of 3 particles (K-D-Dbar)
        do idi=1,3
        vr(ii,idi)=vold(isort(ii),idi)
        pr(ii,idi)=pold(isort(ii),idi)
        enddo
        enddo
        
	do ich=1,3
        do idi=1,3 !vj,pj: jacobi coordinates in 3 channels
        vj(ich,1,idi)=jacobir(ich,2,1)*vr(1,idi)+
     c  jacobir(ich,2,2)*vr(2,idi)+jacobir(ich,2,3)*vr(3,idi)
        vj(ich,2,idi)=jacobir(ich,3,1)*vr(1,idi)+
     c  jacobir(ich,3,2)*vr(2,idi)+jacobir(ich,3,3)*vr(3,idi)
        pj(ich,1,idi)=jacobiq(ich,2,1)*pr(1,idi)+
     c  jacobiq(ich,2,2)*pr(2,idi)+jacobiq(ich,2,3)*pr(3,idi)
        pj(ich,2,idi)=jacobiq(ich,3,1)*pr(1,idi)+
     c  jacobiq(ich,3,2)*pr(2,idi)+jacobiq(ich,3,3)*pr(3,idi)
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc             
        vj(ich,3,idi)=jacobir(ich,1,1)*vr(1,idi)+
     c  jacobir(ich,1,2)*vr(2,idi)+jacobir(ich,1,3)*vr(3,idi)
        pj(ich,3,idi)=jacobiq(ich,1,1)*pr(1,idi)+
     c  jacobiq(ich,1,2)*pr(2,idi)+jacobiq(ich,1,3)*pr(3,idi)
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
        enddo
        enddo
ccccccccccccccccccccccccccccccccccccccccc
c	write(*,*) jacobir(3,2,1)*vold(isort(1),1)+
c     c  jacobir(3,2,2)*vold(isort(2),1)
c     c  +jacobir(3,2,3)*vold(isort(3),1)
c        write(*,*) vj(3,1,1)
c	write(*,*) vr(1,3)*pr(1,3)+vr(2,3)*pr(2,3)
c     c  +vr(3,3)*pr(3,3)
c	write(*,*) vj(2,1,3)*pj(2,1,3)
c     c  +vj(2,2,3)*pj(2,2,3)+vj(2,3,3)*pj(2,3,3)
c	write(*,*) vj(3,2,2)
c	write(*,*) vj(2,1,2)
c	write(*,*) vj(1,1,2)*transga(3,1)+vj(1,2,2)*transdel(3,1)
ccccccccccccccccccccccccccccccccccccccccc
        ppn(1)=pold(i1s,1)+pold(i2s,1)+pold(i3s,1)
        ppn(2)=pold(i1s,2)+pold(i2s,2)+pold(i3s,2)
        ppn(3)=pold(i1s,3)+pold(i2s,3)+pold(i3s,3)
        e=pold(i1s,4)+pold(i2s,4)+pold(i3s,4)
        ypar=0.5*dlog((e+ppn(3))/(e-ppn(3)))
        vpt=
     c  sqrt(ppn(1)*ppn(1)+ppn(2)*ppn(2))
        vppp=
     c  sqrt(ppn(1)*ppn(1)+ppn(2)*ppn(2)+ppn(3)*ppn(3))
        vimass=e*e-ppn(1)*ppn(1)-ppn(2)*ppn(2)-ppn(3)*ppn(3)
     
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc     
        
        do ich=1,3 !coordinates in channel 1
        delr1(ich)=sqrt(vj(ich,1,1)**2+vj(ich,1,2)**2+vj(ich,1,3)**2)
        delr2(ich)=sqrt(vj(ich,2,1)**2+vj(ich,2,2)**2+vj(ich,2,3)**2)
	vippp1(ich)=sqrt(pj(ich,1,1)**2+pj(ich,1,2)**2+pj(ich,1,3)**2)
	vippp2(ich)=sqrt(pj(ich,2,1)**2+pj(ich,2,2)**2+pj(ich,2,3)**2)
 	r1p1(ich)=pj(ich,1,1)*vj(ich,1,1)+
     c  pj(ich,1,2)*vj(ich,1,2)+pj(ich,1,3)*vj(ich,1,3)
	r2p2(ich)=pj(ich,2,1)*vj(ich,2,1)+
     c  pj(ich,2,2)*vj(ich,2,2)+pj(ich,2,3)*vj(ich,2,3)
        r1p2(ich)=pj(ich,2,1)*vj(ich,1,1)+
     c  pj(ich,2,2)*vj(ich,1,2)+pj(ich,2,3)*vj(ich,1,3)
        r2p1(ich)=pj(ich,1,1)*vj(ich,2,1)+
     c  pj(ich,1,2)*vj(ich,2,2)+pj(ich,1,3)*vj(ich,2,3)
        r1r2(ich)=vj(ich,2,1)*vj(ich,1,1)+
     c  vj(ich,2,2)*vj(ich,1,2)+vj(ich,2,3)*vj(ich,1,3)
        p1p2(ich)=pj(ich,2,1)*pj(ich,1,1)+
     c  pj(ich,2,2)*pj(ich,1,2)+pj(ich,2,3)*pj(ich,1,3)
        enddo
     
     
        delr1w=delr1(1)
        delr2w=delr2(1)
        vippp1w=vippp1(1)*5.06773
        vippp2w=vippp2(1)*5.06773
        r1r2w=r1r2(1)
        p1p2w=p1p2(1)*5.06773**2
        r1p1w=r1p1(1)*5.06773
        r1p2w=r1p2(1)*5.06773
        r2p1w=r2p1(1)*5.06773
        r2p2w=r2p2(1)*5.06773
        
        
c        write(173,*) delr1w,vippp1w,delr2w,vippp2w
c        write(173,*) r1r2,p1p2,r1p1,r1p2,r2p1,r2p2
c        write(173,*) r1r2w,p1p2w,r1p1w,r1p2w,r2p1w,r2p2w
        vch=0.
 	do ich=1,3
 	vchi=0.
 	al=transal(ich,1)
        be=transbe(ich,1)
        ga=transga(ich,1)
        del=transdel(ich,1)
c        write(*,*) 'same',al,be,ga,del
c        write(*,*)	
        call wigner_gauss_3b(ich,al,be,ga,del,
     c  delr1w,vippp1w,delr2w,vippp2w,
     c  r1r2w,p1p2w,r1p1w,r1p2w,r2p1w,r2p2w,vchi)
        vch=vch+vchi
c        write(*,*) 'same',ich,vchi
        enddo
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   
        vcross=0.
        do ich1=2,3
        do ich2=1,ich1-1
        vcrossi=0.

        al=transal(ich1,1)
        be=transbe(ich1,1)
        ga=transga(ich1,1)
        del=transdel(ich1,1)
        aa=transal(ich2,1)
        bb=transbe(ich2,1)
        cc=transga(ich2,1)
        dd=transdel(ich2,1)

c        write(*,*) 'cross',al,be,ga,del,aa,bb,cc,dd
c        write(*,*)
c        write(*,*) delr1w,vippp1w,delr2w,vippp2w
c        write(*,*) r1r2,p1p2,r1p1,r1p2,r2p1,r2p2
        call wigner_gauss_3b_cross(ich1,ich2,al,be,ga,del,
     c  aa,bb,cc,dd,
     c  delr1w,vippp1w,delr2w,vippp2w,
     c  r1r2w,p1p2w,r1p1w,r1p2w,r2p1w,r2p2w,vcrossi)
        vcross=vcross+vcrossi
c        write(*,*) 'cross',ich1,vcrossi
        enddo
        enddo
        
        vwigner=vch+vcross
     	write(124,*) i3m,ypar,vpt,vppp,vimass,vwigner
c        endif  
         
        if(vppp.ge.3.2)then
        isucc=1
        endif
        
        return
        end
