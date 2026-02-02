C      PROYECTO DE RAUL PALENZUELA MERINO Y CECILIA POVEDA ZARZA
C      USO: "gfotran proyecto3.f -l lapack"
       PROGRAM PROY3DIA1
       IMPLICIT NONE 
       
       INTEGER N, Z, I, J, L, K, LWORK, INFO
       INTEGER MIN_INDEX_2, MIN_INDEX_1
       PARAMETER (N = 12, Z = 4)
       PARAMETER (LWORK = 10 * N)
       
       DOUBLE PRECISION G(N), C1S(N), C2S(N)
       DOUBLE PRECISION T(N,N), V(N,N), S(N,N)
       DOUBLE PRECISION V1SD(N,N), V2SD(N,N)
       DOUBLE PRECISION V1SEX(N,N), V2SEX(N,N)
       DOUBLE PRECISION S_COPIA(N,N), VJKIL(N,N,N,N)
       DOUBLE PRECISION ENERGIA_TOTAL, ET, SUMA
       DOUBLE PRECISION BETA(N), WORK(LWORK), ALPHAI(N)
       DOUBLE PRECISION A(N,N), ALPHAR(N)
       DOUBLE PRECISION VL(N,N), VR(N,N), E1S, E2S
       DOUBLE PRECISION N22S, N21S, N2S, N1S
       
C      INICIALIZAR VALORES DE G
       G(1)  = 0.25D0
       G(2)  = 0.5D0
       G(3)  = 0.75D0
       G(4)  = 1.1D0
       G(5)  = 1.5D0
       G(6)  = 2.0D0
       G(7)  = 4.5D0
       G(8)  = 6.0D0
       G(9)  = 7.0D0
       G(10) = 9.0D0
       G(11) = 11.0D0
       G(12) = 13.0D0
     
C      INICIALIZAR C1S, C2S Y ENERGIA_TOTAL A 0.D0
       DO I = 1, N
          C1S(I) = 0.D0
          C2S(I) = 0.D0
       END DO
       
       ENERGIA_TOTAL = 0.D0
       ET = 10.D0
       
C      CALCULAR MATRIZ T
       DO J = 1, N
          DO I = 1, N
             T(J,I) = (4.D0 * (G(J) * G(I))**(5.D0/2.D0)) /
     &                ((G(J) + G(I))**3.D0) 
               print*, i, j, T(j, i)
          END DO
       END DO

C      CALCULAR MATRIZ V
       DO J = 1, N
          DO I = 1, N
             V(J,I) = (Z * 4.D0 * (G(J) * G(I))**(3.D0/2.D0)) /
     &                ((G(J) + G(I))**2.D0)
          END DO
       END DO

C      CALCULAR TENSOR VJKIL
       DO L = 1, N
          DO I = 1, N
             DO K = 1, N
                DO J = 1, N
                   VJKIL(J,K,I,L) = 32.D0 *
     &                 (G(J) * G(K) * G(I) * G(L))**(3.D0/2.D0) /
     &                 ((G(J) + G(I))**2.D0 * (G(K) + G(L))**2.D0) *
     &                 (G(J)**2.D0 + G(I)**2.D0 + G(K)**2.D0 + 
     &                  G(L)**2.D0 + 3.D0 * G(I) * G(L) + 
     &                  3.D0 * G(J) * G(K) + 3.D0 * G(I) * G(K) + 
     &                  3.D0 * G(J) * G(L) + 2.D0 * G(I) * G(J) + 
     &                  2.D0 * G(K) * G(L)) /
     &                 (G(J) + G(I) + G(K) + G(L))**3.D0
                  print*, I, J, K, L, VJKIL(J, K, I, L)
                END DO
             END DO
          END DO
       END DO

C      ABRIR ARCHIVO PARA DATOS
       OPEN(1, FILE = 'datos.dat')
       
C      INFORMACION INICIAL
       PRINT *, '================================================='
       PRINT *, '    CALCULO HARTREE-FOCK PARA ATOMO DE BERILIO'
       PRINT *, '================================================='
       PRINT *, 'Autores: Raul Palenzuela Merino y Cecilia Poveda Zarza'
       PRINT *, 'Configuracion: 1s² 2s²'
       PRINT *, 'Z = ', Z
       PRINT *, 'Base: ', N, ' funciones de Slater'
       PRINT *, 'Criterio de convergencia: 1.0E-8'
       PRINT *, '================================================='
       PRINT *, ''
       
C      BUCLE PRINCIPAL
       PRINT *, 'INICIANDO PROCESO ITERATIVO...'
       PRINT *, ''
       
  420  IF (ABS(ET - ENERGIA_TOTAL) / 
     &     ABS(ET + ENERGIA_TOTAL) .GT. 1.D-8) THEN
          
          ENERGIA_TOTAL = ET
       
C         CALCULAR POTENCIALES
          DO J = 1, N
             DO I = 1, N
                V1SD(J,I)  = 0.D0
                V2SD(J,I)  = 0.D0
                V1SEX(J,I) = 0.D0
                V2SEX(J,I) = 0.D0
                
                DO K = 1, N
                   DO L = 1, N
                      V1SD(J,I)  = V1SD(J,I)  + 
     &                             C1S(K) * C1S(L) * VJKIL(J,K,I,L)
                      V2SD(J,I)  = V2SD(J,I)  + 
     &                             C2S(K) * C2S(L) * VJKIL(J,K,I,L)
                      V1SEX(J,I) = V1SEX(J,I) + 
     &                             C1S(K) * C1S(L) * VJKIL(J,K,L,I)
                      V2SEX(J,I) = V2SEX(J,I) + 
     &                             C2S(K) * C2S(L) * VJKIL(J,K,L,I) 
                   END DO
                END DO
             END DO
          END DO
       
C         CALCULAR MATRIZ S Y MATRIZ A
          DO I = 1, N
             DO J = 1, N
                S(J,I)       = 8.D0 * (G(J) * G(I))**(3.D0/2.D0) /
     &                         (G(J) + G(I))**3.D0 
                S_COPIA(J,I) = S(J, I)
                A(J,I)       = T(J,I) - V(J,I) + 2 * V1SD(J,I) + 
     &                         2 * V2SD(J,I) - V1SEX(J,I) - V2SEX(J,I)
             END DO
          END DO
       
C         RESOLVER PROBLEMA DE AUTOVALORES GENERALIZADO
          CALL DGGEV('N', 'V', N, A, N, S_COPIA, N, ALPHAR,  
     &         ALPHAI, BETA, VL, N, VR, N, WORK, LWORK, INFO)
       
C         VERIFICAR ERROR EN DGGEV
          IF (INFO .NE. 0) THEN
             PRINT *, 'ERROR EN DGGEV. INFO = ', INFO
             STOP
          END IF
       
C         ENCONTRAR INDICES DE LOS DOS AUTOVALORES MAS BAJOS
          MIN_INDEX_1 = 1
          DO I = 2, N
             IF (ALPHAR(I) / BETA(I) .LT. 
     &           ALPHAR(MIN_INDEX_1) / BETA(MIN_INDEX_1)) THEN
                MIN_INDEX_1 = I
             END IF
          END DO

          MIN_INDEX_2 = 1
          DO I = 2, N
             IF (ALPHAR(I) / BETA(I) .LT. 
     &           ALPHAR(MIN_INDEX_2) / BETA(MIN_INDEX_2) .AND. 
     &           I .NE. MIN_INDEX_1) THEN
                MIN_INDEX_2 = I
             END IF
          END DO

C         ACTUALIZAR COEFICIENTES
          DO I = 1, N
             C1S(I) = VR(I, MIN_INDEX_1)
             C2S(I) = VR(I, MIN_INDEX_2)
          END DO

          E1S = ALPHAR(MIN_INDEX_1) / BETA(MIN_INDEX_1)
          E2S = ALPHAR(MIN_INDEX_2) / BETA(MIN_INDEX_2)
       
C         NORMALIZAR COEFICIENTES
          N21S = 0.D0
          N22S = 0.D0
          DO J = 1, N
             DO I = 1, N
                N21S = N21S + C1S(J) * S(J,I) * C1S(I)
                N22S = N22S + C2S(J) * S(J,I) * C2S(I)
             END DO
          END DO
       
          N1S = SQRT(N21S)
          N2S = SQRT(N22S)
          
          DO I = 1, N
             C1S(I) = C1S(I) / N1S
             C2S(I) = C2S(I) / N2S
          END DO 
       
C         CALCULAR ENERGÍA TOTAL
          SUMA = 0.D0
          DO J = 1, N
             DO I = 1, N
                DO K = 1, N
                   DO L = 1, N
                      SUMA = SUMA + VJKIL(I,K,J,L) *
     &                       (C1S(I) * C1S(K) * C1S(J) * C1S(L) +
     &                       C2S(I) * C2S(K) * C2S(J) * C2S(L) +
     &                       4 * C1S(I) * C2S(K) * C1S(J) * C2S(L) -
     &                       2 * C1S(I) * C2S(K) * C2S(J) * C1S(L))
                   END DO
                END DO
             END DO
          END DO

          ET = 2 * E1S + 2 * E2S - SUMA
          
C         MOSTRAR RESULTADOS DE LA ITERACION
          PRINT *, ' - RESULTADOS ITERACION'
          PRINT *, 'Energias orbitales:'
          PRINT *, '  ε1s = ', E1S, ' u.a.'
          PRINT *, '  ε2s = ', E2S, ' u.a.'
          PRINT *, 'Energia total: E = ', ET, ' u.a.'
          PRINT *, 'Diferencia relativa: ', 
     &             ABS(ET - ENERGIA_TOTAL) / ABS(ET + ENERGIA_TOTAL)
          PRINT *, ''
          
          WRITE(1, *) ET
          
          GOTO 420
       END IF
       
C      RESULTADOS FINALES
       PRINT *, '================================================='
       PRINT *, '           CONVERGENCIA ALCANZADA'
       PRINT *, '================================================='
       PRINT *, ''
       PRINT *, 'RESULTADOS FINALES:'
       PRINT *, ''
       PRINT *, '  ENERGIAS DE ORBITALES:'
       PRINT *, '    Energia orbital 1s (ε1s) = ', E1S, ' u.a.'
       PRINT *, '    Energia orbital 2s (ε2s) = ', E2S, ' u.a.'
       PRINT *, ''
       PRINT *, '  ENERGIA TOTAL DEL SISTEMA:'
       PRINT *, '    E = ', ET, ' u.a.'
       PRINT *, ''
       CLOSE(1)
       END PROGRAM