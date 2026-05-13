	MODULE abcd
	IMPLICIT NONE
	
	INTEGER ihadron,ibody,imode,imass,imnum,i2bnum,i3bnum,nmain
	INTEGER iorder(3,2)
	INTEGER i2border(5,100,2)
	INTEGER isum2b(5)
	INTEGER kp(40000,2),kpold(40000,2),ktem(40000,2)
	INTEGER kfu(5),kfsum2b(5),kfsum3b(5),kfhad2b(5),kfhad3b(5)
	DOUBLE PRECISION ptcut
	DOUBLE PRECISION out2body(10,5),out2bodyb(10,5),out3body(10,5),out3bodyb(10,5)     
	DOUBLE PRECISION sum2body(10,5),sum2bodyb(10,5),sum3body(10,5),sum3bodyb(10,5)
	DOUBLE PRECISION hadronmass2b(5),hadronmass3b(5),uvmass(5),amacut(10)
	DOUBLE PRECISION hadronp2b(5),hadronp3b(5)
	DOUBLE PRECISION radius2b(5),radius3b(5),radius2bu(5),radius3bu(5)
	DOUBLE PRECISION pold(40000,5),vold(40000,5),ptem(40000,5),vtem(40000,5)
	DOUBLE PRECISION rapidity2b(5),rapidity3b(5)
	DOUBLE PRECISION factor2b(5),factor3b(5)
        DOUBLE PRECISION sumwigner_2b(5),sumwigner_2b_b(5),sumwignerf_2b(5),sumwignerf_2b_b(5)
        DOUBLE PRECISION sumwigner_3b(5),sumwigner_3b_b(5),sumwignerf_3b(5),sumwignerf_3b_b(5)
        DOUBLE PRECISION outwigner_2b(5),outwigner_2b_b(5),outwignerf_2b(5),outwignerf_2b_b(5)
        DOUBLE PRECISION outwigner_3b(5),outwigner_3b_b(5),outwignerf_3b(5),outwignerf_3b_b(5)
        DOUBLE PRECISION rn2b(50),vn2b(50),an2b(50),rn3b(10),vn3b(10),an3b(3,10,10),alpha(10,10),beta(10,10)
        DOUBLE PRECISION jacobiq(3,3,3),jacobir(3,3,3)
        DOUBLE PRECISION transal(3,3),transbe(3,3),transga(3,3),transdel(3,3)
        DOUBLE PRECISION momentumt(20),meannum(20),meanmo(20)
        end module

