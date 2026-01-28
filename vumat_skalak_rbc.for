
C  A.2  Skalak Model VUMAT Subroutine  (by Mohamed Eraky)

      subroutine vumat(
C    variables
     1 nblock, ndir, nshr, nstatev, nfieldv, nprops, lanneal,
     2 stepTime, totalTime, dt, cmname, coordMp, charLength,
     3 props, density, strainInc, relSpinInc,
     4 tempOld, stretchOld, defgradOld, fieldOld,
     5 stressOld, stateOld, enerInternOld, enerInelasOld,
     6 tempNew, stretchNew, defgradNew, fieldNew,
C     Write only variables
     7 stressNew, stateNew, enerInternNew, enerInelasNew )

      implicit none
      include 'vaba_param.inc'

C  Abaqus interface

      dimension props(nprops), density(nblock), coordMp(nblock),
     1 charLength(nblock), strainInc(nblock,ndir+nshr),
     2 relSpinInc(nblock,nshr), tempOld(nblock),
     3 stretchOld(nblock,ndir+nshr), defgradOld(nblock,ndir+nshr+nshr),
     4 fieldOld(nblock,nfieldv), stressOld(nblock,ndir+nshr),
     5 stateOld(nblock,nstatev), enerInternOld(nblock),
     6 enerInelasOld(nblock), tempNew(nblock),
     7 stretchNew(nblock,ndir+nshr), defgradNew(nblock,ndir+nshr+nshr),
     8 fieldNew(nblock,nfieldv), stressNew(nblock,ndir+nshr),
     9 stateNew(nblock,nstatev), enerInternNew(nblock),
     1 enerInelasNew(nblock)

      character*80 cmname

C  Constants

      parameter( ZERO = 0.d0, ONE = 1.d0, TWO = 2.d0, THREE = 3.d0,
     1          THIRD = ONE/THREE, HALF = 0.5d0, TWO_THIRDS = TWO/THREE,
     2          THREE_HALFS = 1.5d0, FOUR = 4.d0 )

C  Storage for stretch tensor and Skalak quantities

C     Stretch tensor U (2x2), Green strain e, right Cauchy strain B=U^2,
C     second Piola stress S, and B^2
      real U(2,2), e(2,2), B(2,2), S(2,2), B2(2,2)
      real C10, C01, W_I1, W_I2, I_1, I_2, J
      integer i

C  Material constants

      C10 = props(1)
      C01 = props(2)

      do i = 1, nblock

C  Stretch tensor (symmetric) - corotational frame

         U(1,1) = stretchNew(i,1)
         U(1,2) = stretchNew(i,4)
         U(2,1) = U(1,2)
         U(2,2) = stretchNew(i,2)


C  Right Cauchy strain tensor: B = U*U (corotational frame)

         B(1,1) = U(1,1)**2 + U(1,2)**2
         B(2,2) = U(2,2)**2 + U(1,2)**2
         B(1,2) = U(1,1)*U(1,2) + U(1,2)*U(2,2)
         B(2,1) = B(1,2)

C  Cauchy squared: B2 = B*B = U*U*U*U (corotational frame)

         B2(1,1) = B(1,1)**2 + B(1,2)*B(2,1)
         B2(2,2) = B(2,1)*B(1,2) + B(2,2)**2
         B2(1,2) = B(1,1)*B(1,2) + B(1,2)*B(2,2)
         B2(2,1) = B2(1,2)

C  Green–Lagrangian strain tensor e (Skalak appendix)

         e(1,1) = HALF*(B(1,1) - ONE)
         e(2,2) = HALF*(B(2,2) - ONE)
         e(1,2) = HALF*(B(1,2))
         e(2,1) = e(1,2)

C  Invariants defined by Skalak (Appendix)

         I_1 = TWO*( e(1,1) + e(2,2) )
         I_2 = I_1 + FOUR*( e(1,1)*e(2,2) - e(1,2)**2 )

C  Derivatives of strain energy function
C  (C10, C01 are material constants)

         W_I1 = (C10/4.0)*( I_1 + 1.0 )
         W_I2 = (-C10/4.0) + (C01/4.0)*I_2

C  Second Piola–Kirchhoff stress tensor
         S(1,1) = TWO*W_I1 + (TWO + FOUR*e(2,2))*W_I2
         S(1,2) = -FOUR*e(1,2)*W_I2
         S(2,1) = -FOUR*e(1,2)*W_I2
         S(2,2) = TWO*W_I1 + (TWO + FOUR*e(1,1))*W_I2

C  Jacobian
         J = U(1,1)*U(2,2) - U(1,2)**2

C  Cauchy stresses: sigma = (1/J) * U * S * U
C  Abaqus ordering (1)=11, (2)=22, (3)=33, (4)=12 for plane stress/shell

         stressNew(i,1) =
     1      (1.0/J) * ( U(1,1)*( S(1,1)*U(1,1) + S(2,1)*U(1,2) ) +
     2                 U(2,1)*( S(1,2)*U(1,1) + S(2,2)*U(1,2) ) )

         stressNew(i,2) =
     1      (1.0/J) * ( U(1,2)*( S(1,1)*U(2,1) + S(2,1)*U(2,2) ) +
     2                 U(2,2)*( S(1,2)*U(2,1) + S(2,2)*U(2,2) ) )

         stressNew(i,4) =
     1      (1.0/J) * ( U(1,1)*( S(1,1)*U(2,1) + S(2,1)*U(2,2) ) +
     2                 U(2,1)*( S(1,2)*U(2,1) + S(2,2)*U(2,2) ) )

C----- out-of-plane components  -----------
         strainInc(i,3) = 0.0
         stressNew(i,3) = 0.0

      end do

C----------------------------------------------------------------------
C  Optional debug I/O 
C----------------------------------------------------------------------
C     open(105, file='F:\TBNR_Tawfik\DEBUG.txt', position='append')
C     WRITE(105,*) '*********************************************'
C     WRITE(105,*) defgradNew(1,3)   ! example debug quantity
C     WRITE(105,*) '*********************************************'
C     close(105)

      return
      end
