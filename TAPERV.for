C	Bulk data generator vKK01
C	v22 June 2018
C	one "CONSTANT"; one "VARIABLE" file
C	VARIABLE file supports
C	               -  BC
C	               -  THETA
C	               -  SKEW
C     -----------------------------------------------------------------
C     VIBRATION ANALYSIS OF RECTANGULAR AND SKEW PLATE ,CUTOUT,CENTRAL
C      LUMPMASS,WITHOUT LUMP, AND SHELL (WITH TAPERED THICKNESS ALNG. X-DIRN.)
      IMPLICIT DOUBLE PRECISION(A-H,O-Z) 
	INTEGER openstatus, readstatus 
      DIMENSION DGP(3),NOD(420,9),X(9),Y(9),KIND(18000),
     >BB(8,45),BTD(45,8),BTDB(45,45),ESM(45,45),D(8,8),WF(3),
     >XG(2000),YG(2000),GSM(3600000),GP(2),ELOAD(9),
     >THETA(20),C(9),EBS(45,45),MAS(45,45),NDOFSB(10),
     >NBC(4),ESM2(45,45),ESM3(45,45),SF(9),EMM(9,9),
     >EMM1(45,45),GMM(3600000),MIND(18000),U(18000,12),
     >V(18000,12),W(18000,12),BD(12),ERR(12),IELEMM(99)
      
	 OPEN(7,FILE='C.txt')                    !constant inputs file
        open (9, file = 'V.txt', status = 'old', 
     >  action = 'read', iostat = openstatus)
        if (openstatus > 0) stop 'error on opening unit 9'
        OPEN(8,FILE='OUTPUT.txt',action = 'write', access = 'append')!output
	OPEN(10,FILE='FF.txt',action = 'write', access = 'append')

      PI=4.0*ATAN(1.0)
      DGP(1)=-0.577350269189626
      DGP(2)=-DGP(1)
      GP(1)=-1.0
      GP(2)=-GP(1)
      WF(1)=1.0
      WF(2)=WF(1)
      READ(7,*)XL,YL,RO,RX,RY,ALFA,T1,T2,WT
      WRITE(8,402)XL,YL,RO,RX,RY,ALFA,T1,T2, WT
402   FORMAT(2X,' XL = ',F10.4, ' YL = ',F10.4, 'RO = ',F10.4,
     *'RX = ',F10.4,'RY = ',F10.4,'ALFA = ',F10.4, 'T1 = ',F10.4, 
     *'T2 = ',F10.4,'WT = ',F10.4)
      READ(7,*)NXD,NYD
      WRITE(8,403)NXD 
403   FORMAT(2X,'NO. OF DIVISION IN X DIRECTION NXD = ',I4)
      WRITE(8,404)NYD 
404   FORMAT(2X,'NO. OF DIVISION IN Y DIRECTION NYD = ',I4)
C      READ(7,*)(NBC(I),I=1,4)
C      WRITE(8,405)(NBC(I),I=1,4) 
C405   FORMAT(2X,'BOUNDARY CONDITION CODE ARE = ',4I4)
      READ(7,*)NLAYER 
      WRITE(8,34)NLAYER
34    FORMAT(2X,'NO. OF LAYER IS',I4)
C      READ(7,*)(THETA(I),I=1,NLAYER)
C      WRITE(8,*)(THETA(I),I=1,NLAYER)
c36    FORMAT(2X,'ANGLES OF LAYERS ARE',4I4)
      READ(7,*)E1,E2,ANU1,ANU2,T,G12,G13,G23,THS,ZS
      WRITE(8,*)'  MATERIAL PROPERTIES ARE'
      WRITE(8,*)E1,E2,ANU1,ANU2,T,G12,G13,G23,THS,ZS 
c409   FORMAT(5X,'E1 = ',G15.5,' E2 = ',G15.5,'  ANU1 = ',G15.5,
c     * ' ANU2 = ',G15.5,' T=',  G15.5,' G12=', G15.5,'G13=',G15.5,
c     *'G23=', G15.5,'THS=',G12.4,'ZS=',G15.3)
      READ(7,*)NSBC
      WRITE(8,222)NSBC
222   FORMAT(2X,'THE NO. OF SPECIAL BOUNDRY CONDITION ARE =',I5)
      IF(NSBC.GT.0)THEN
      READ(7,*)(NDOFSB(I),I=1,NSBC)
      WRITE(8,333)(NDOFSB(I),I=1,NSBC) 
333   FORMAT(2X,'NO. OF DEG.OF FRE. OF SPECIAL BOUNDRY COND.=',10I5)
      ENDIF
      READ(7,*)WT    
      WRITE(8,410)WT
410   FORMAT(2X,' WT = ',F10.4)
C      WRITE(*,*)'WT=',WT
	READ(7,*)IEEL
	WRITE(8,*)'NO OF ELMTS TO BE ELIMINATED FOR CUTOUT=', IEEL
	READ(7,*)(IELEMM(I),I=1,IEEL)
	WRITE(8,*)'GLOBAL NO OF ELENTS TO BE ELIMIND FOR CUTOUT'
	WRITE(8,*)(IELEMM(I),I=1,IEEL)
	

      DO
      READ(9,  *, iostat = readstatus)NBC(1),NBC(2),NBC(3),NBC(4),
	>(THETA(I),I=1,NLAYER), ALFA
      IF (readstatus .NE. 0) exit !!! end of file
      WRITE(*,*)'BC is', NBC(1),NBC(2),NBC(3),NBC(4)
	WRITE(*,*)(THETA(I),I=1,NLAYER)
	WRITE(*,*)'Skew is',ALFA, ' degree'

	GSM = 0
      GMM = 0



      NNODE=(NXD*2+1)*(NYD*2+1)
      NT=NNODE*5
      NBH=((NYD*2+1)*2+3)*5
      WRITE(8,411)NELM,NNODE,NT,NBH
411   FORMAT(2X,'NELM = ',I4,' NNODE = ',I4,' NT = ',I4,' NBH = ',I4)
      ALFA=ALFA*PI/180.0
      ALFA1=PI/2.0-ALFA
      DYL=YL/(FLOAT(NYD)*2.0)
      DXL=XL/(FLOAT(NXD)*2.0)
      DO 10 I=1,NXD*2+1
      DO 10 J=1,NYD*2+1
      XG((NYD*2+1)*(I-1)+J)=DXL*(I-1)+DYL*(J-1)*COS(ALFA1)
      YG((NYD*2+1)*(I-1)+J)=DYL*(J-1)*SIN(ALFA1)
c      XG((NYD*2+1)*(I-1)+J)=DXL*(I-1)
c      YG((NYD*2+1)*(I-1)+J)=DYL*(J-1)
10    CONTINUE
      DO 20 I=1,NXD
      DO 20 J=1,NYD
      IELM=NYD*(I-1)+J
      NOD(IELM,1)=(I-1)*2*(NYD*2+1)+(J-1)*2+1
      NOD(IELM,2)=NOD(IELM,1)+(NYD*2+1)
      NOD(IELM,3)=NOD(IELM,2)+(NYD*2+1)
      NOD(IELM,4)=NOD(IELM,3)+1
      NOD(IELM,5)=NOD(IELM,4)+1
      NOD(IELM,6)=NOD(IELM,5)-(NYD*2+1)
      NOD(IELM,7)=NOD(IELM,6)-(NYD*2+1)
      NOD(IELM,8)=NOD(IELM,7)-1
      NOD(IELM,9)=NOD(IELM,6)-1
20    CONTINUE
c      CALL RGD(E1,E2,ANU1,ANU2,T,THETA,NLAYER,D,G12,G13,G23,PI)
      DO 1000 IXD=1,NXD
      DO 1000 IYD=1,NYD
      IELM=(IXD-1)*NXD+IYD
      DO 15 I=1,45
      DO 15 J=1,45
      MAS(I,J)=0.0
      EMM1(I,J)=0.0
15    ESM(I,J)=0.0
      DO 11 I=1,9
      DO 11 J=1,9
11    EMM(I,J)=0.0
      I1=IELM/NYD
      I2=I1*NYD
      IF (I2.EQ.IELM) THEN
      ICOL=I1
      ELSE
      ICOL=I1+1
      ENDIF
      IROW=IELM-(ICOL-1)*NYD
      XC=(2*ICOL-1)*DXL
      DO 5 I=1,9
      II=NOD(IELM,I)
      X(I)=XG(II)
5     Y(I)=YG(II)
      DO 12 IG=1,2
      DO 12 JG=1,2
      ZI=DGP(IG)
      ETA=DGP(JG) 
      TXI=T1+(T2-T1)*(XC+DXL*ZI)/XL
c      T=TXI/NLAYER
      CALL RGD(E1,E2,ANU1,ANU2,T,THETA,NLAYER,D,G12,G13,G23,PI)
      CALL BBM(ZI,ETA,BB,X,Y,AJAC,C,ZS,RX,RY,SF)
      DO 40 I=1,45
      DO 40 J=1,8
      BTD(I,J)=0.0
      DO 40 K=1,8
40    BTD(I,J)=BTD(I,J)+BB(K,I)*D(K,J)
      DO 50 I=1,45
      DO 50 J=1,45
      BTDB(I,J)=0.0
      DO 50 K=1,8
50    BTDB(I,J)=BTDB(I,J)+BTD(I,K)*BB(K,J)
      DO 60 I=1,45
      DO 60 J=1,45
60    ESM(I,J)=ESM(I,J)+BTDB(I,J)*AJAC*WF(IG)*WF(JG)
      DO 400 I=1,9
      DO 400 J=1,9
400   EMM(I,J)=EMM(I,J)+SF(I)*SF(J)*RO*T*NLAYER*AJAC*WF(IG)*WF(JG)
	DO 401 I=1,9
	DO 401 J=1,9
	II=(I-1)*5
      JJ=(J-1)*5
      EMM1(II+1,JJ+1)=EMM(I,J)
	EMM1(II+2,JJ+2)=EMM(I,J)
      EMM1(II+3,JJ+3)=EMM(I,J)
	EMM1(II+4,JJ+4)=EMM(I,J)*((T*NLAYER)**2.0)/12.0
401	EMM1(II+5,JJ+5)=EMM(I,J)*((T*NLAYER)**2.0)/12.0
C      WT=(XL*YL*RO*T*NLAYER)/(NXD*NYD)
C      DO 343 I=1,9
C343    ELOAD(I)=0.0
C      ELOAD(1)=WT/16.0
C      ELOAD(3)=ELOAD(1)
C      ELOAD(5)=ELOAD(1)
C      ELOAD(7)=ELOAD(1)
C      ELOAD(2)=ELOAD(1)*2.0
C      ELOAD(4)=ELOAD(1)*2.0
C      ELOAD(6)=ELOAD(1)*2.0
C      ELOAD(8)=ELOAD(1)*2.0
C      ELOAD(9)=ELOAD(1)*4.0
C      DO 71 I=1,9
C      II=(I-1)*5+3
c      EMM(II-1,II-1)=ELOAD(I)
c      EMM(II-2,II-2)=ELOAD(I)
C71    EMM(II,II)=ELOAD(I)
12    CONTINUE
C     ********FOR SKEW PLATE PROBLEM**********
C      WRITE(8,101)((EMM(I,J),J=1,10),I=1,10) 
C101   FORMAT(10G12.3)
c      DO IE=1,IEEL
c      INDEL=IELEMM(IE)
c	IF(INDEL.EQ.IELM) GO TO 2121
c	ENDDO

      IF(IXD.EQ.1)THEN 
      CALL BDTRL(ESM,ALFA,ESM2)
      CALL ASSEM(ESM2,IELM,NOD,NBH,GSM)
      CALL ASSEM(EMM1,IELM,NOD,NBH,GMM)      
      ENDIF
      IF(IXD.EQ.NXD)THEN 
      CALL BDTRR(ESM,ALFA,ESM3)
      CALL ASSEM(ESM3,IELM,NOD,NBH,GSM)
      CALL ASSEM(EMM1,IELM,NOD,NBH,GMM)      
      ENDIF  
      IF(IXD.GT.1. AND. IXD.LT.NXD)THEN      
      CALL ASSEM(ESM,IELM,NOD,NBH,GSM)
      CALL ASSEM(EMM1,IELM,NOD,NBH,GMM)      
      ENDIF
c      CALL ASSEM(ESM,IELM,NOD,NBH,GSM)
c      CALL ASSEM(EMM1,IELM,NOD,NBH,GMM)      

c2121   CONTINUE
1000    CONTINUE
      CALL CRUNCH(GSM,KIND,NBH,NT)
      CALL CRUNCH(GMM,MIND,NBH,NT)      
      K=((2*NYD+1)*NXD+NYD)*5+3      
      K=MIND(K)
C      WRITE(*,*)'GMM=',K,GMM(K)
      CALL LUMPM(MIND,GMM,WT,NXD,NYD)
      DO 111 I=1,NT
      II=KIND(I)
      IF(GSM(II) .EQ. 0.0) GSM(II)=100.0
111   CONTINUE
      CALL BDRY(NBC,NXD,NYD,KIND,GSM)
      IF(NSBC.GT.0)THEN
      DO 101 I=1,NSBC
      II=KIND(NDOFSB(I))
101   GSM(II)=GSM(II)*1.0E15
      ENDIF    

C      SUBROUTINE R8USIV(N,L,LD,G,GD,NK,NA,U,V,W,BD,ERR,IER,NRQD,M)
C      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
C      DOUBLE PRECISION L(NK)
C      DIMENSION G(NA),U(18000,M),V(18000,M),W(18000,M),BD(M),ERR(M)
C      INTEGER GD(N),LD(N)
C     DATA NOI,TOLVEC,GES,IRENT,LET,LOCK,INT/40,1.E-04,0.,0,0,1,1/
C       N = No. of equations / d.o.f.     NRQD = No.of frequency required
C       M = N + 50% of N (acts as buffer for error)
C       BD= vector containing frequencies  ERR = vector containg errors
C       L = overall stiffness matrix        LD = index of diagonals of L
C       G = overall mass matrix             GD = index of diagonals of G
C       W = Eigen Vectors (similarly, U,V required for internal iterations)
      CALL R8USIV(NT,GSM,KIND,GMM,MIND,NNN,NNN,U,V,W,BD,ERR,IER,8,12)
	
      DNOT= (E2*(T*NLAYER)**3.0)/(12.0*(1.0-ANU1*ANU2))
	XX=SQRT((RO*T*NLAYER)/DNOT)
	WRITE(10,*) BD(1)*XX,(BD(2)*XX)-(BD(1)*XX)
	WRITE(*,*)  BD(1)*XX,(BD(2)*XX)-(BD(1)*XX)
 
      ENDDO
      END

************************************************************************
      SUBROUTINE LUMPM(MIND,GMM,WT,NXD,NYD)
      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION GMM(3600000),MIND(18000)
      K=((2*NYD+1)*NXD+NYD)*5+3      
      K=MIND(K)
      GMM(K)=GMM(K)+WT
      RETURN
      END           

************************************************************************
      SUBROUTINE MMAT9(GMM,RO,T,NLAYER,NXD,NYD,XL,YL,ALFA1)
      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION GMM(3600000)
      AREA=XL*YL
      WT=AREA*RO*T*NLAYER/(4.0*NXD*NYD)
      DO 100 I=1,(2*NYD+1)
      K=I*5-2
      GMM(K)=WT/2.0
      IF(I.EQ.1.OR.I.EQ.(2*NYD+1))GMM(K)=GMM(K)/2.0
100   CONTINUE
      DO 400 J=1,NXD*2-1
      DO 200 I=1,(2*NYD+1)
      K=((2*NYD+1)*J*5)+I*5-2
      GMM(K)=WT
      IF(I.EQ.1.OR.I.EQ.(2*NYD+1))GMM(K)=GMM(K)/2.0
200   CONTINUE
400   CONTINUE
      KK=NXD*2*(2*NXD+1)
      DO 300 I=KK+1,KK+(2*NYD+1)
      K=I*5-2
      GMM(K)=WT/2
      IF(I.EQ.KK+1.OR.I.EQ.(KK+(2*NYD+1)))GMM(K)=GMM(K)/2.0
300   CONTINUE
      RETURN
      END           

************************************************************************
      SUBROUTINE BBM(ZI,ETA,BB,X,Y,AJAC,C,ZS,RX,RY,SF)
      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION BB(8,45),X(9),Y(9),ANZ(9),ANE(9),AN(9),C(9),SF(9)
      AN(1)=(ETA*(ETA-1.0)*(ZI-1.0)*ZI)/4.0
      AN(2)=-(ZI*ZI-1.0)*ETA*(ETA-1.0)/2.0
      AN(3)=(ETA*(ETA-1.0)*(ZI+1.0)*ZI)/4.0
      AN(4)=-((ETA-1.0)*(ETA+1.0)*(ZI+1.0)*ZI)/2.0
      AN(5)=(ETA*(ETA+1.0)*(ZI+1.0)*ZI)/4.0
      AN(6)=-ETA*(ZI+1.0)*(ETA+1.0)*(ZI-1.0)/2.0
      AN(7)=(ETA*(ETA+1.0)*(ZI-1.0)*ZI)/4.0
      AN(8)=-((ETA-1.0)*(ETA+1.0)*(ZI-1.0)*ZI)/2.0
      AN(9)=(ZI+1.0)*(ZI-1.0)*(ETA-1.0)*(ETA+1.0)
      ANZ(1)=ETA*(ETA-1.0)*(2.0*ZI-1.0)/4.0
      ANZ(2)=-ZI*ETA*(ETA-1.0)
      ANZ(3)=ETA*(ETA-1.0)*(2.0*ZI+1.0)/4.0
      ANZ(4)=-(ETA-1.0)*(ETA+1.0)*(2.0*ZI+1.0)/2.0
      ANZ(5)=ETA*(ETA+1.0)*(2.0*ZI+1.0)/4.0
      ANZ(6)=-ETA*ZI*(ETA+1.0)
      ANZ(7)=ETA*(ETA+1.0)*(2.0*ZI-1.0)/4.0
      ANZ(8)=-(ETA-1.0)*(ETA+1.0)*(2.0*ZI-1.0)/2.0
      ANZ(9)=2.0*ZI*(ETA-1.0)*(ETA+1.0)
      ANE(1)=ZI*(ZI-1.0)*(2.0*ETA-1.0)/4.0
      ANE(2)=-(ZI-1.0)*(ZI+1.0)*(2.0*ETA-1.0)/2.0
      ANE(3)=ZI*(ZI+1.0)*(2.0*ETA-1.0)/4.0
      ANE(4)=-ZI*ETA*(ZI+1.0)
      ANE(5)=ZI*(ZI+1.0)*(2.0*ETA+1.0)/4.0
      ANE(6)=-(ZI+1.0)*(ZI-1.0)*(2.0*ETA+1.0)/2.0
      ANE(7)=ZI*(ZI-1.0)*(2.0*ETA+1.0)/4.0
      ANE(8)=-ZI*ETA*(ZI-1.0)
      ANE(9)=2.0*ETA*(ZI+1.0)*(ZI-1.0)
      DXDZ=0.0
      DXDE=0.0
      DYDZ=0.0
      DYDE=0.0
      DO 20 I=1,9
      DXDZ=DXDZ+ANZ(I)*X(I)
      DXDE=DXDE+ANE(I)*X(I)
      DYDZ=DYDZ+ANZ(I)*Y(I)
20    DYDE=DYDE+ANE(I)*Y(I)
      AJAC=DXDZ*DYDE-DXDE*DYDZ
      DZDX=DYDE/AJAC
      DEDX=-DYDZ/AJAC
      DZDY=-DXDE/AJAC
      DEDY=DXDZ/AJAC
      DO 10 I=1,9
      BB(1,(I-1)*5+1)=ANZ(I)*DZDX+ANE(I)*DEDX
      BB(1,(I-1)*5+2)=0.0
      BB(1,(I-1)*5+3)=0.0-AN(I)*RX
      BB(1,(I-1)*5+4)=0.0
      BB(1,(I-1)*5+5)=0.0
      BB(2,(I-1)*5+1)=0.0
      BB(2,(I-1)*5+2)=ANZ(I)*DZDY+ANE(I)*DEDY
      BB(2,(I-1)*5+3)=0.0-AN(I)*RY
      BB(2,(I-1)*5+4)=0.0
      BB(2,(I-1)*5+5)=0.0
      BB(3,(I-1)*5+1)=ANZ(I)*DZDY+ANE(I)*DEDY
      BB(3,(I-1)*5+2)=ANZ(I)*DZDX+ANE(I)*DEDX
      BB(3,(I-1)*5+3)=0.0
      BB(3,(I-1)*5+4)=0.0
      BB(3,(I-1)*5+5)=0.0
      BB(4,(I-1)*5+4)=-(ANZ(I)*DZDX+ANE(I)*DEDX)
      BB(4,(I-1)*5+3)=0.0
      BB(4,(I-1)*5+5)=0.0
      BB(4,(I-1)*5+1)=0.0
      BB(4,(I-1)*5+2)=0.0
      BB(5,(I-1)*5+1)=0.0
      BB(5,(I-1)*5+2)=0.0
      BB(5,(I-1)*5+3)=0.0
      BB(5,(I-1)*5+4)=0.0
      BB(5,(I-1)*5+5)=-(ANZ(I)*DZDY+ANE(I)*DEDY)
      BB(6,(I-1)*5+1)=0.0
      BB(6,(I-1)*5+2)=0.0
      BB(6,(I-1)*5+3)=0.0
      BB(6,(I-1)*5+4)=-(ANZ(I)*DZDY+ANE(I)*DEDY)
      BB(6,(I-1)*5+5)=-(ANZ(I)*DZDX+ANE(I)*DEDX)
      BB(7,(I-1)*5+3)=(ANZ(I)*DZDX+ANE(I)*DEDX)
      BB(7,(I-1)*5+4)=-AN(I)
      BB(7,(I-1)*5+5)=0.0
      BB(7,(I-1)*5+1)=0.0
      BB(7,(I-1)*5+2)=0.0
      BB(8,(I-1)*5+1)=0.0
      BB(8,(I-1)*5+2)=0.0
      BB(8,(I-1)*5+3)=(ANZ(I)*DZDY+ANE(I)*DEDY)
      BB(8,(I-1)*5+4)=0.0
      BB(8,(I-1)*5+5)=-AN(I)
      C(I)=AN(I)
10    CONTINUE
      DO 1 I=1,9
1     SF(I)=0.0      
      DO 2 I=1,9
2     SF(I)=AN(I)      
      RETURN
      END
**************************SUBROUTINE ASSEM*****************************
      SUBROUTINE ASSEM(ESTIF,IMEM,NOD,NBH,GSTIF)
      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION GSTIF(3600000),ESTIF(45,45),NOD(420,9)
      NP=5
      DO 55 II=1,9
      IG=(NOD(IMEM,II)-1)*NP
      IL=(II-1)*NP
      DO 55 I=1,NP
      MMI=IG+I
      MMM=MMI-1
      IMI=IL+I
      DO 55 JJ=1,9
      JG=(NOD(IMEM,JJ)-1)*NP
      JL=(JJ-1)*NP
      DO 55 J=1,NP
      NNJ=JG+J
      JNJ=JL+J
      IF(NNJ.GT.MMI)GO TO 55
      IF(MMI-NBH)35,35,40
   35 KJJ=MMM*(MMM+1)/2+NNJ
      KKJ=KJJ
      GO TO 45
   40 KKJ=NBH*(NBH+1)/2
      LROW=(MMM-NBH+1)*NBH+NNJ-MMI
      KKJ=KKJ+LROW
   45 CONTINUE
      GSTIF(KKJ)=GSTIF(KKJ)+ESTIF(IMI,JNJ)
   55 CONTINUE
      RETURN
      END
**************************SUBROUTINE CRUNCH******************************
      SUBROUTINE CRUNCH(GSTIF,KIND,NBH,NPT)
      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION AK(8500),GSTIF(3600000),KIND(18000)
      IST=1
      IEND=0
      DO 10 JJ=1,NBH
      I=(JJ*(JJ-1))/2
      DO 2 II=1,JJ
      AK(II)=GSTIF(I+II)
 2    CONTINUE
      CALL SEARCH(AK,JJ,IST,IEND,GSTIF)
      KIND(JJ)=IEND
   10 CONTINUE
      DO 20 JJ=NBH+1,NPT
      I=I+NBH
      DO 4 II=1,NBH
      AK(II)=GSTIF(I+II)
 4    CONTINUE
      CALL SEARCH(AK,NBH,IST,IEND,GSTIF)
      KIND(JJ)=IEND
   20 CONTINUE
      RETURN
      END
**************************SUBROUTINE SEARCH******************************
      SUBROUTINE SEARCH(AK,NB,IST,IEND,GSTIF)
      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION AK(8500),GSTIF(3600000)
      DO 20 II=1,NB
      IF(AK(II))10,20,10
   10 IBL=II
      GO TO 30
   20 CONTINUE
      IBL=NB
   30 CONTINUE
      ICOUNT=NB-IBL+1
      IEND=IEND+ICOUNT
      DO 40 II=IST,IEND
      JJ=II-IST+IBL
      GSTIF(II)=AK(JJ)
   40 CONTINUE
      IST=IST+ICOUNT
      RETURN
      END
**************************SUBROUTINE DECOM****************************
      SUBROUTINE DECOM(IER,GSM,LD,NPT)
**    DECOMPOSES A SYMMETRIC MATRIX INTO CHOLESKY FACTORS   **
      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION GSM(3600000),LD(18000)
      N=NPT
      XCM=1.0
      GSM(1)=SQRT(GSM(1))
      DO 1 I=2,N
      IQ=LD(I)-I
      M1=1+LD(I-1)-IQ
      DO 2 J=M1,I
      NN=0
      EL=GSM(J+IQ)
      IF(J-1)10,2,10
   10 CONTINUE
      KK=LD(J)-J
      NN=1+LD(J-1)-KK
      NN=MAX0(NN,M1)
      IF(NN-J)15,2,15
   15 CONTINUE
      J1=J-1
      DO 3 K=NN,J1
    3 EL=EL-GSM(IQ+K)*GSM(KK+K)
    2 GSM(J+IQ)=EL/GSM(LD(J))
      IF(EL .LE. 0)GO TO 5
      XC=1.0/GSM(I+IQ)
      IF(XC-XCM)1,20,20
   20 CONTINUE
      XCM=XC
      JCM=I
    1 GSM(LD(I))=SQRT(EL)
      ICM=INT(DLOG10(XCM))+1
      IER=2
      GO TO 6
    5 IER=3
      N=-N
      WRITE(8,*)'ERROR***   STIFFNESS MATRIX NOT POSITIVE DEFINITE'
    6 RETURN
      END

      SUBROUTINE RGD(E1,E2,ANU1,ANU2,T,THETA,NLAYER,D,G12,G13,G23,PI)
      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION THETA(20),D(8,8),QB(3,3),SB(2,2)
      Q11=E1/(1.0-ANU1*ANU2)
      Q12=ANU1*E2/(1.0-ANU1*ANU2)
      Q22=E2/(1.0-ANU1*ANU2)
      Q33=G12
      DO 501 I=1,8
      DO 501 J=1,8
501   D(I,J)=0.0
      DO 500 ILAYER=1,NLAYER
      TH=THETA(ILAYER)
      TH=TH*PI/180.0
      ST=SIN(TH)
      CT=COS(TH)
      QB(1,1)=Q11*(CT**4)+2.0*(Q12+2.0*Q33)*(CT*ST)**2+Q22*(ST**4)
      QB(1,2)=(Q11+Q22-4.0*Q33)*(CT*ST)**2+Q12*(ST**4+CT**4)
      QB(2,2)=Q11*(ST**4)+2.0*(Q12+2.0*Q33)*(CT*ST)**2+Q22*(CT**4)
      QB(1,3)=(Q11-Q12-2.0*Q33)*ST*(CT**3)+(Q12-Q22+2.0*Q33)*
     >(ST**3)*CT
      QB(2,3)=(Q11-Q12-2.0*Q33)*CT*(ST**3)+(Q12-Q22+2.0*Q33)*
     >ST*(CT**3)
      QB(3,3)=(Q11+Q22-2.0*Q12-2.0*Q33)*(ST*CT)**2+Q33*(ST**4+CT**4)
      QB(2,1)=QB(1,2)
      QB(3,1)=QB(1,3)
      QB(3,2)=QB(2,3)
      SB(1,1)=G13*(CT**2)+G23*(ST**2)
      SB(1,2)=G13*CT*ST-G23*ST*CT
      SB(2,1)=SB(1,2)
      SB(2,2)=G13*(ST**2)+G23*(CT**2)
      H=T*FLOAT(NLAYER)
      H1=H/2.0
      Z1=-H1+(ILAYER-1)*T
      Z2=Z1+T
      DO 502 I=1,3
      DO 502 J=1,3
      D(I,J)=D(I,J)+QB(I,J)*T
      D(I,J+3)=D(I,J+3)+QB(I,J)*(Z2**2-Z1**2)/2.0
      D(I+3,J)=D(I+3,J)+QB(I,J)*(Z2**2-Z1**2)/2.0
      D(I+3,J+3)=D(I+3,J+3)+QB(I,J)*(Z2**3-Z1**3)/3.0
502   CONTINUE
      DO 503 I=1,2
      DO 503 J=1,2
      D(I+6,J+6)=D(I+6,J+6)+SB(I,J)*T/1.2
503   CONTINUE
500   CONTINUE
c      WRITE(8,*)'D MATRIX'
c      WRITE(8,600)((D(I,J),J=1,8),I=1,8)
c600   FORMAT(8G15.3)           
      RETURN
      END
***********************************************************************
      SUBROUTINE BDRY(NBC,NXD,NYD,KIND,GSM)
C      CALL BDRY(NBC1,NBC2,NBC3,NBC4,NXD,NYD,KIND,GSM)
      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION GSM(3600000),KIND(18000),NBC(4),INBD12(5,4),INBD34(5,4)
      DATA INBD12/1,1,1,0,1, 1,1,1,1,1,  0,0,0,0,0, 1,0,0,1,0/ 
      DATA INBD34/1,1,1,1,0, 1,1,1,1,1,  0,0,0,0,0, 0,1,0,0,1/ 
C      DATA INBD12/1,0,1,0,1, 1,1,1,1,1,  0,0,0,0,0, 1,0,0,1,0/ 
C      DATA INBD34/0,1,1,1,0, 1,1,1,1,1,  0,0,0,0,0, 0,1,0,0,1/ 
c      DATA INBD12/1,1,0,1,1,0, 1,1,1,1,1,1,  0,0,0,0,0,0, 0,0,1,1,0,1/ 
c      DATA INBD34/1,0,1,1,0,1, 1,1,1,1,1,1,  0,0,0,0,0,0, 0,1,0,1,1,0/ 
      NY=NYD*2+1
      NN=NY*NXD*10
      DO 10 K=1,2
      NC=NBC(K)
      DO 10 I=1,5
      IF(INBD12(I,NC).GT.0)THEN
      DO 20 J=1,NY
      II=(J-1)*5+I+(K-1)*NN
      III=KIND(II)
20    GSM(III)=GSM(III)*1.0E15
      ENDIF
10    CONTINUE
      DO 30 K=1,2
      NC=NBC(K+2)
      DO 30 I=1,5
      IF(INBD34(I,NC).GT.0)THEN
      DO 40 J=1,NXD*2+1
      II=(J-1)*NY*5+I+(K-1)*(NY-1)*5
      III=KIND(II)
40    GSM(III)=GSM(III)*1.0E15
      ENDIF
30    CONTINUE
      RETURN
      END

**************************SUBROUTINE R8USIV******************************
      SUBROUTINE R8USIV(N,L,LD,G,GD,NK,NA,U,V,W,BD,ERR,IER,NRQD,M)
C     LOWEST EIGENVALUES AND EIGENVECTORS
	IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DOUBLE PRECISION L(NK)
      DIMENSION G(NA),U(18000,M),V(18000,M),W(18000,M),BD(M),ERR(M)
      INTEGER GD(N),LD(N)
C     DATA NOI,TOLVEC,GES,IRENT,LET,LOCK,INT/40,1.E-04,0.,0,0,1,1/
C       N = No. of equations / d.o.f.     NRQD = No.of frequency required
C       M = N + 50% of N (acts as buffer for error)
C       BD= vector containing frequencies  ERR = vector containg errors
C       L = overall stiffness matrix        LD = index of diagonals of L
C       G = overall mass matrix             GD = index of diagonals of G
C       W = Eigen Vectors (similarly, U,V required for internal iterations)
C                        WRITE(8,*)'R8USIV Subroutine'
C                        WRITE(8,12)(I,LD(I),L(LD(I)),I=1,N)
C12                      FORMAT((1x,3(i2,2x,i4,2x,F10.3,5x)))
C     NOI=80
      NOI=100
C     TOLVEC= 1.0E-6
      TOLVEC= 1.0E-4
      GES=0.0
      IRENT=0
      LET=0
      LOCK=1
      INT=1
C     M=NRQD*1.5+1
      CALL R8URED(L,LD,NK,N,IER)
      IF(N .LT. 0)THEN
        WRITE(*,*)'N < 0.'
        RETURN
      ENDIF
      IF(IRENT .EQ. 2)CALL R8UPRE(W,U,L,LD,NK,M,N,1,IRENT)
      CALL R8URAN(U,N,M,IRENT,GES)
      CALL R8UORT(U,N,M,1)
   50 CALL R8UBAC(U,V,L,LD,NK,N,M,LOCK)
      CALL R8UPRE(V,W,G,GD,NA,N,M,LOCK,0)
      CALL R8UFOR(W,V,L,LD,NK,N,M,LOCK)
      CALL R8UDEC(U,V,W,BD,N,M,LOCK,TOLVEC)
      CALL R8URAN(W,N,M,IRENT,GES)
      CALL R8UORT(W,N,M,LOCK)
      CALL R8UERR(U,W,BD,ERR,N,M,NRQD,LOCK,TOLVEC,LET)
      DO 20 I=1,N
      DO 20 J=LOCK,M
   20 U(I,J)=W(I,J)
      IF(LET-1)15,10,15
   15 CONTINUE
      IF(NOI-INT)11,16,16
   16 CONTINUE
      INT=INT+1
      GO TO 50
   10 IER=0
      GO TO 120
   11 IER=1
  120 CALL R8UBAC(U,W,L,LD,NK,N,M,1)
      DO 121 J=1,M
      EL=0.0
      IF(BD(J) .LE. 0.0) GO TO 140
C       WRITE(*,*)BD(J)
      IF(J .LE. NRQD) BD(J)=1./SQRT(BD(J))
  140 CONTINUE
      DO 122 I=1,N
      IF(ABS(W(I,J))-EL)130,130,125
  125 CONTINUE
      EL=ABS(W(I,J))
  130 CONTINUE
  122 CONTINUE
      IF (EL .EQ. 0.) GO TO 150
      EL=1./EL
      DO 123 I=1,N
  123 W(I,J)=W(I,J)*EL
  121 CONTINUE
  150 CONTINUE
      IF(IER.EQ.1)THEN
      WRITE(8,*)' NO OF ITERATION HAS BEEN EXCEEDED THE MAX. VALUE'
      STOP
      ENDIF
      RETURN
      END
**************************SUBROUTINE R8URED******************************
      SUBROUTINE R8URED(L,LD,NK,N,IER)
**    DECOMPOSES A SYMMETRIC MATRIX INTO CHOLESKY FACTORS   **
	IMPLICIT DOUBLE PRECISION(A-H,O-Z)
	DOUBLE PRECISION L(NK)
      INTEGER Q,LD(N)
      XCM=1.0
C      WRITE(*,*)1,'st DIAGONAL = ',L(1)
      L(1)=SQRT(L(1))
      DO 1 I=2,N
      Q=LD(I)-I
      M1=1+LD(I-1)-Q
      DO 2 J=M1,I
      NN=0
      EL=L(J+Q)
      IF(J-1)10,2,10
   10 CONTINUE
      KK=LD(J)-J
      NN=1+LD(J-1)-KK
      NN=MAX0(NN,M1)
      IF(NN-J)15,2,15
   15 CONTINUE
      J1=J-1
      DO 3 K=NN,J1
    3 EL=EL-L(Q+K)*L(KK+K)
    2 L(J+Q)=EL/L(LD(J))
      IF(EL .LE. 0)GO TO 5
      XC=1./L(I+Q)
      IF(XC-XCM)1,20,20
   20 CONTINUE
      XCM=XC
C      JCM=I
C      WRITE(*,*)I,'th DIAGONAL = ',EL
    1 L(LD(I))=SQRT(EL)
C      ICM=INT(DLOG10(XCM))+1
      IER=2
      GO TO 6
    5 IER=3
      N=-N
      WRITE(8,*)'ERROR***   STIFFNESS MATRIX NOT POSITIVE DEFINITE'
      WRITE(8,*)I,J
    6 RETURN
      END
**************************SUBROUTINE R8UPRE******************************
      SUBROUTINE R8UPRE(U,V,L,LD,NA,N,M,LOCK,IRENT)
**    PERFORMS PREMULTIPLICATION V=AU       **
	IMPLICIT DOUBLE PRECISION(A-H,O-Z)
        DOUBLE PRECISION L(NA),U(18000,M),V(18000,M),LK
      INTEGER Q,LD(N)
      DO 1 I=1,N
      LK=L(LD(I))
      DO 1 K=LOCK,M
    1 V(I,K)=U(I,K)*LK
      DO 8 I=2,N
      Q=LD(I)-I
      M1=1+LD(I-1)-Q
      DO 8 K=LOCK,M
      IF(M1-I)10,8,10
   10 CONTINUE
      IF(IRENT-2)15,6,15
   15 CONTINUE
      I1=I-1
      DO 5 J=M1,I1
    5 V(I,K)=V(I,K)+L(J+Q)*U(J,K)
    6 CONTINUE
      DO 4 J=M1,I1
      V(J,K)=V(J,K)+L(J+Q)*U(I,K)
    4 CONTINUE
    8 CONTINUE
      RETURN
      END
**************************SUBROUTINE R8URAN******************************
      SUBROUTINE R8URAN(U,N,M,IRENT,GES)
**    INPUTS RANDOM NUMBERS INTO U    **
	IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION U(18000,M)
      K=1
      IF(IRENT .NE. 0)K=M
      IRENT=1
      DO 1 I=1,N
      DO 1 J=K,M
      IF(GES .EQ. 0.0)GES=0.31415926
      Y=GES*GES
    2 Y=Y*10.0
      IF(Y-1.0)2,5,5
    5 CONTINUE
      NZ=Y
      Y=Y-NZ
      U(I,J)=Y
    1 GES=Y
      RETURN
      END
**************************SUBROUTINE R8UORT******************************
      SUBROUTINE R8UORT(W,N,M,LOCK)
**    ORTHONORMALISES VECTORS IN W BY  SCHMIDT PROCESS    **
	IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION W(18000,M)
      DO 1 I=LOCK,M
      DO 1 J=1,I
      EL=0.0
      DO 4 K=1,N
    4 EL=EL+W(K,J)*W(K,I)
      IF(I-J)10,5,10
   10 CONTINUE
      DO 6 K=1,N
    6 W(K,I)=W(K,I)-EL*W(K,J)
      GO TO 1
    5 D=1.0/SQRT(EL)
      DO 3 K=1,N
      W(K,I)=D*W(K,I)
    3 CONTINUE
    1 CONTINUE
      RETURN
      END
**************************SUBROUTINE R8UBAC******************************
      SUBROUTINE R8UBAC(U,V,L,LD,NK,N,M,LOCK)
**    SOLVES LT*V=U BY BACK SUBSTITUTION     **
	IMPLICIT DOUBLE PRECISION(A-H,O-Z)
        DOUBLE PRECISION L(NK),U(18000,M),V(18000,M)
      INTEGER Q,LD(N)
      DO 20 K=LOCK,M
      DO 20 I=1,N
   20 V(I,K)=U(I,K)/L(LD(I))
      DO 22 IT=2,N
      I=N+2-IT
      I1=I-1
      Q=LD(I)-I
      M1=1+LD(I-1)-Q
      IF(M1-I)10,22,10
   10 CONTINUE
      DO 21 J=M1,I1
      DO 21 K=LOCK,M
      V(J,K)=V(J,K)-L(J+Q)*V(I,K)/L(LD(J))
   21 CONTINUE
   22 CONTINUE
      RETURN
      END
**************************SUBROUTINE R8UFOR******************************
      SUBROUTINE R8UFOR(U,V,L,LD,NK,N,M,LOCK)
**    SOLVES LV=U BY FORWARD SUBSTITUTION      **
	IMPLICIT DOUBLE PRECISION(A-H,O-Z)
	DOUBLE PRECISION L(NK)
      DIMENSION U(18000,M),V(18000,M)
      INTEGER LD(N),Q
      DO 12 K=LOCK,M
   12 V(1,K)=U(1,K)/L(1)
      DO 13 I=2,N
      Q=LD(I)-I
      M1=1+LD(I-1)-Q
      DO 13 K=LOCK,M
      EL=0.0
      IF(M1-I)10,13,10
   10 CONTINUE
      I1=I-1
      DO 14 J=M1,I1
   14 EL=EL+L(J+Q)*V(J,K)
   13 V(I,K)=(U(I,K)-EL)/L(LD(I))
      RETURN
      END
**************************SUBROUTINE R8UDEC******************************
      SUBROUTINE R8UDEC(U,V,W,BD,N,M,LOCK,TOLVEC)
**    SORTS VECTORS IN U,V IN ASCENDING ORDER OF EIGENVALUES    **
	IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION U(18000,M),V(18000,M),W(18000,M),BD(M)
C     THIS SECTION CALCULATES THE EIGENVALUES
      DO 1 J=LOCK,M
      EL=0.0
      DO 2 I=1,N
    2 EL=EL+U(I,J)*V(I,J)
    1 BD(J)=EL
C     THIS SECTION TESTS THAT THE EIGEN VALUES ARE IN
C     DECENDING ORDER AND IF NOT SORTS THEM
      LOC1=LOCK+1
      DO 3 J=LOC1,M
      I=J
    4 K=I-1
      PQ=ABS(BD(K))-ABS(BD(I))
      IF(PQ)20,20,3
   20 CONTINUE
      EL=BD(I)
      BD(I)=BD(K)
      BD(K)=EL
      DO 5 II=1,N
      EL=U(II,I)
      EL1=V(II,I)
      U(II,I)=U(II,K)
      V(II,I)=V(II,K)
      U(II,K)=EL
      V(II,K)=EL1
    5 CONTINUE
      I=I-1
      KKL=I-1-LOCK
      IF(KKL)3,3,4
    3 CONTINUE
C     THIS SECTION CALCULATES THE INTERACTION BETWEEN
C     THE ITERATION VECTORS AND DECOUPLE THEM
   39 DO 6 I=1,N
      DO 6 J=LOCK,M
    6 W(I,J)=V(I,J)
      DO 8 I=LOCK,M
      I1=I-1
      IF(I-1)25,8,25
   25 CONTINUE
      DO 7 J=LOCK,I1
      EL=0.0
      DO 9 K=1,N
    9 EL=EL+U(K,I)*V(K,J)
      EL=-2.*EL
      Q=BD(I)-BD(J)
      IF(ABS(Q/BD(J))-TOLVEC)30,30,10
   30 CONTINUE
      IF(ABS(EL/BD(J))-TOLVEC)40,40,10
   40 CONTINUE
      EL=0.0
      GO TO 7
   10 ELL=SQRT(Q*Q+4.*EL*EL)
      IF(Q .LT. 0.0)ELL=-ELL
      EL=EL/(Q+ELL)
      DO 13 K=1,N
      W(K,I)=W(K,I)-EL*V(K,J)
   13 W(K,J)=W(K,J)+EL*V(K,I)
    7 CONTINUE
    8 CONTINUE
      RETURN
      END
**************************SUBROUTINE R8UERR******************************
      SUBROUTINE R8UERR(U,W,BD,ERR,N,M,NRQD,LOCK,TOLVEC,LET)
**    ESTIMATES ERRORS IN COMPUTING EIGENVECTORS    **
	IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION U(18000,M),W(18000,M),BD(M),ERR(M)
      AN=N
      DO 2 J=LOCK,M
      ER=0.0
      IF(BD(J))6,6,50
   50 CONTINUE
      DO 1 I=1,N
      EL=U(I,J)-W(I,J)
    1 ER=ER+EL*EL
      GO TO 2
    6 DO 8 I=1,N
      EL=U(I,J)+W(I,J)
    8 ER=ER+EL*EL
    2 ERR(J)=SQRT(ER/AN)
    5 IF(TOLVEC-ERR(LOCK))4,3,3
    3 ERR(LOCK)=-ERR(LOCK)
      LOCK=LOCK+1
      IF(NRQD-LOCK)10,5,5
   10 CONTINUE
      LET=1
    4 RETURN
      END
*********************************************************************
      SUBROUTINE BDTRL(ESM,ALFA,ESM2)
      IMPLICIT DOUBLE PRECISION(A-H,O-Z) 
      DIMENSION ESM(45,45),T(45,45),T1(5,5),TK(45,45),ESM2(45,45)
      CA=COS(ALFA)
      SA=SIN(ALFA)
      DO 10 I=1,5
      DO 10 J=1,5
10    T1(I,J)=0.0
      T1(1,1)=CA
      T1(1,2)=-SA
      T1(2,1)=SA
      T1(2,2)=CA
      T1(3,3)=1.0
      T1(4,4)=CA
      T1(4,5)=-SA
      T1(5,4)=SA
      T1(5,5)=CA
      DO 20 I=1,45
      DO 20 J=1,45
      IF(I.EQ.J)THEN
      T(I,J)=1.0
      ELSE
      T(I,J)=0.0
      ENDIF
20    CONTINUE
      DO 30 I=1,5
      DO 30 J=1,5
30    T(I,J)=T1(I,J)
      DO 31 II=7,8
      DO 31 I=1,5
      DO 31 J=1,5
      IG=(II-1)*5+I
      JG=(II-1)*5+J
31    T(IG,JG)=T1(I,J)
      DO 40 I=1,45
      DO 40 J=1,45
      TK(I,J)=0.0
      DO 40 K=1,45
40    TK(I,J)=TK(I,J)+T(I,K)*ESM(K,J)
      DO 50 I=1,45
      DO 50 J=1,45
      ESM2(I,J)=0.0
      DO 50 K=1,45
50    ESM2(I,J)=ESM2(I,J)+TK(I,K)*T(J,K)
      RETURN
      END
*********************************************************************
      SUBROUTINE BDTRR(ESM,ALFA,ESM3)
      IMPLICIT DOUBLE PRECISION(A-H,O-Z) 
      DIMENSION ESM(45,45),T(45,45),T1(5,5),TKK(45,45),ESM3(45,45)
      CA=COS(ALFA)
      SA=SIN(ALFA)
      DO 10 I=1,5
      DO 10 J=1,5
10    T1(I,J)=0.0
      T1(1,1)=CA
      T1(1,2)=-SA
      T1(2,1)=SA
      T1(2,2)=CA
      T1(3,3)=1.0
      T1(4,4)=CA
      T1(4,5)=-SA
      T1(5,4)=SA
      T1(5,5)=CA
      DO 20 I=1,45
      DO 20 J=1,45
      IF(I.EQ.J)THEN
      T(I,J)=1.0
      ELSE
      T(I,J)=0.0
      ENDIF
20    CONTINUE
      DO 331 II=3,5
      DO 331 I=1,5
      DO 331 J=1,5
      IG=(II-1)*5+I
      JG=(II-1)*5+J
331    T(IG,JG)=T1(I,J)
      DO 40 I=1,45
      DO 40 J=1,45
      TKK(I,J)=0.0
      DO 40 K=1,45
40    TKK(I,J)=TKK(I,J)+T(I,K)*ESM(K,J)
      DO 50 I=1,45
      DO 50 J=1,45
      ESM3(I,J)=0.0
      DO 50 K=1,45
50    ESM3(I,J)=ESM3(I,J)+TKK(I,K)*T(J,K)
      RETURN
      END

