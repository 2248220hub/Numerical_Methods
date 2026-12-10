MODULE RNG

CONTAINS
!************************************************************************************!
! FUNCTION : ran3                                                                   *!
!************************************************************************************!
!            Generates a random number with a chosen algorithm                      *!
!*           Source: Press et al.,Numerical recipes in Fortran 77 Version 2.07      *!
!************************************************************************************!
FUNCTION ran3(idum)

!--------------------------------------------------------------------

  !
  !  Random numbers
  !
  INTEGER idum
  INTEGER MBIG,MSEED,MZ

  DOUBLE PRECISION ran3,FAC
  PARAMETER (MBIG=1000000000,MSEED=161803398,MZ=0,FAC=1.d0/MBIG)

  INTEGER i,iff,ii,inext,inextp,k
  INTEGER mj,mk,ma(55)

  SAVE iff,inext,inextp,ma
  DATA iff /0/
  IF(idum.LT.0.OR.iff.EQ.0)THEN
     iff=1
     mj=MSEED-iabs(idum)
     mj=MOD(mj,MBIG)
     ma(55)=mj
     mk=1
     loop1:DO i=1,54
        ii=MOD(21*i,55)
        ma(ii)=mk
        mk=mj-mk
        IF(mk.LT.MZ)mk=mk+MBIG
        mj=ma(ii)
     ENDDO loop1


     loop2:DO  k=1,4
        loop3:DO  i=1,55
           ma(i)=ma(i)-ma(1+MOD(i+30,55))
           IF(ma(i).LT.MZ)ma(i)=ma(i)+MBIG
        ENDDO loop3
     ENDDO loop2
     inext=0
     inextp=31
     idum=1
  ENDIF
  inext=inext+1
  IF(inext.EQ.56)inext=1
  inextp=inextp+1
  IF(inextp.EQ.56)inextp=1
  mj=ma(inext)-ma(inextp)
  IF(mj.LT.MZ)mj=mj+MBIG
  ma(inext)=mj
  ran3=mj*FAC
  RETURN

END FUNCTION ran3

!************************************************************************************!
! FUNCTION : ran2                                                                   *!
!************************************************************************************!
!            Generates a random number with a chosen algorithm                      *!
!*           Source: Press et al.,Numerical recipes in Fortran 77 Version 2.07      *!
!************************************************************************************!
FUNCTION ran2(idum)
      INTEGER idum,IM1,IM2,IMM1,IA1,IA2,IQ1,IQ2,IR1,IR2,NTAB,NDIV
      REAL ran2,AM,EPS,RNMX
      PARAMETER (IM1=2147483563,IM2=2147483399,AM=1./IM1,IMM1=IM1-1, &
      IA1=40014,IA2=40692,IQ1=53668,IQ2=52774,IR1=12211,IR2=3791, &
      NTAB=32,NDIV=1+IMM1/NTAB,EPS=1.2e-7,RNMX=1.-EPS)
      INTEGER idum2,j,k,iv(NTAB),iy
      SAVE iv,iy,idum2
      DATA idum2/123456789/, iv/NTAB*0/, iy/0/
      if (idum <= 0) then
        idum=max(-idum,1)
        idum2=idum
        do 11 j=NTAB+8,1,-1

          k=idum/IQ1
          idum=IA1*(idum-k*IQ1)-k*IR1
          if (idum < 0) idum=idum+IM1
          if (j <= NTAB) iv(j)=idum
11      continue
        iy=iv(1)
      endif
      k=idum/IQ1
      idum=IA1*(idum-k*IQ1)-k*IR1
      if (idum < 0) idum=idum+IM1
      k=idum2/IQ2
      idum2=IA2*(idum2-k*IQ2)-k*IR2
      if (idum2 < 0) idum2=idum2+IM2
      j=1+iy/NDIV
      iy=iv(j)-idum2
      iv(j)=idum
      if(iy < 1)iy=iy+IMM1
      ran2=min(AM*iy,RNMX)
      return
      END FUNCTION ran2

END MODULE RNG
