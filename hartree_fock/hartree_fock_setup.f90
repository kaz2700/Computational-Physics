       program parte3
       implicit none
       integer i, j, l, k, N, Z, LWORK, INFO
       double precision g, T, V_N, V, V1s_D, V2s_D, V1s_Ex, V2s_Ex, S
       double precision c1s, c2s, ET, S_copia, WORK
       integer min_index1, min_index2
       double precision eigenvalue, e1s, e2s, ET_new
       
       double precision A, alphar, alphai, beta, VL, VR, Norma1s
       double precision Norma2s, suma

       parameter(N=12, Z=4, LWORK = 10*N)


       dimension g(N)
       dimension T(N,N), V_N(N,N), V(N,N,N,N), V1s_D(N,N)
       dimension V2s_D(N,N), V1s_Ex(N,N), V2s_Ex(N,N), S(N,N)
       dimension c1s(N), c2s(N), S_copia(N, N), A(N, N)
       dimension alphar(N), alphai(N), beta(N), VL(N, N), VR(N, N)
       dimension WORK(N)

       g(1) = 0.25d0
       g(2) = 0.5d0
       g(3) = 0.75d0
       g(4) = 1.1d0
       g(5) = 1.5d0
       g(6) = 2.0d0
       g(7) = 4.5d0
       g(8) = 6.0d0
       g(9) = 7.0d0
       g(10) = 9.0d0
       g(11) = 11.0d0
       g(12) = 13.0d0

C      INIZIALIZAR c1s, c2s y ET       

       do i = 1, N
         c1s(i) = 0.d0
         c2s(i) = 0.d0
       end do

       ET = 0.d0
       ET_new = 100.d0

C     DEFINIR Tji    

       do i = 1, N
         do j = 1, N
           T(j, i) = 8.d0/2.d0 *
     &               (g(j)*g(i))**(5.d0/2.d0) / 
     &               (g(j) + g(i))**3.d0
         end do
       end do

C      DEFINIR VNji       

       do i = 1, N
         do j = 1, N
           V_N(j, i) = Z * 4.d0 *
     &                 (g(j)*g(i))**(3.d0/2.d0) / 
     &                 (g(j) + g(i))**2.d0
         end do
       end do

C      DEFINIR Vjkil       

       do i = 1, N
         do j = 1, N
           do k = 1, N
             do l = 1, N
               V(j, k, i, l) = 32.d0 *
     &           ( g(j) * g(k) * g(i) * g(l) )**(3.d0/2.d0) /
     &           ( ( g(j) + g(i) )**2.d0 * ( g(k) + g(l) )**2.d0 ) 
     &           * 
     &           ( g(j)**2 + g(i)**2 + g(k)**2 + g(l)**2 +
     &             3 * g(i) * g(l) + 3 * g(j) * g(k) +
     &             3 * g(i) * g(k) + 3 * g(j) * g(l) + 
     &             2 * g(i) * g(j) + 2 * g(k) * g(l)
     &           ) / 
     &           ( g(j) + g(i) + g(k) + g(l) )**3.d0
             end do
           end do
         end do
       end do

C      DEFINIR Sji       

       do i = 1, N
         do j = 1, N
           S(j, i) = 8 * ( g(j) * g(i) )**(3.d0/2.d0) /
     &               ( g(j) + g(i) )**3.d0
         end do
       end do

       do while (abs(ET-ET_new).GT.1.d-8)
         ET = ET_new
  
C        DEFINIR VARIAS FUNCIONES     

         do i = 1, N
           do j = 1, N
             V1s_D(j, i) = 0.d0
             V2s_D(j, i) = 0.d0
             V1s_Ex(j, i) = 0.d0
             V2s_Ex(j, i) = 0.d0

             do k = 1, N
               do l = 1, N

C        DEFINIR V1sDji       

                 V1s_D(j, i) = V1s_D(j, i) +
     &             c1s(k) * c1s(l) * V(j, k, i, l)

C        DEFINIR V2sDji  

                 V2s_D(j, i) = V2s_D(j, i) +
     &             c2s(k) * c2s(l) * V(j, k, i, l)

C        DEFINIR V2sEXji  

                 V1s_Ex(j, i) = V1s_Ex(j, i) +
     &             c1s(k) * c1s(l) * V(j, k, l, i)

C        DEFINIR V2sEXji  

                 V2s_Ex(j, i) = V2s_eX(j, i) +
     &             c2s(k) * c2s(l) * V(j, k, l, i)          

               end do
             end do
           end do
         end do

         do i = 1, N
           do j = 1, N
             A(j, i) = T(j, i) - V_N(j, i) + 
     &         2 * V1s_D(j, i) + 2 * V2s_D(j, i) -
     &         V1s_Ex(j, i) - V2s_Ex(j, i)
           end do
         end do

         do i = 1, N
           do j = 1, N
             S_copia(i, j) = S(i, j)
           end do
         end do

         CALL DGGEV('N', 'V', N, A, N, S_copia, N, alphar, 
     &         alphai, beta, VL, N, VR, N, WORK, LWORK, INFO)

         min_index1 = 1
         e1s = alphar(1)/beta(1)
         do i = 2, N
           eigenvalue = alphar(i)/beta(i)
           if (eigenvalue.LT.e1s)then
             e1s = eigenvalue;
             min_index1 = i
           end if
         end do

         min_index2 = 1
         e2s = alphar(1)/beta(1)
         do i = 2, N
           eigenvalue = alphar(i)/beta(i)
           if (eigenvalue.LT.e2s.and.i.ne.min_index1) then
             e2s = eigenvalue;
             min_index2 = i
           end if
         end do

         do i = 1, N
           c1s(i) = VR(i, min_index1)
           c2s(i) = VR(i, min_index2)
         end do
      
         Norma1s = 0
         Norma2s = 0
         do i = 1, N
           do j = 1, N
             Norma1s = Norma1s + c1s(j) * S(j, i) * c1s(i)
             Norma2s = Norma2s + c2s(j) * S(j, i) * c2s(i)
           end do
         end do
         Norma1s = sqrt(Norma1s)
         Norma2s = sqrt(Norma2s)

         do i = 1, N
           c1s(i) = c1s(i) / Norma1s
           c2s(i) = c2s(i) / Norma2s
         end do

C        CALCULAR LA ENERGIA   
         suma = 0
         do i = 1, N
           do j = 1, N
             do k = 1, N
               do l = 1, N
                 suma = suma +
     &           V(i, k, j, l) * (
     &           c1s(i) * c1s(k) * c1s(j) * c1s(l) +
     &           c2s(i) * c2s(k) * c2s(j) * c2s(l) +
     &           4 * c1s(i) * c2s(k) * c1s(j) * c2s(l) -
     &           2 * c1s(i) * c2s(k) * c2s(j) * c1s(l)
     &           ) 
               end do
             end do
           end do
         end do
 
         ET_new = 2*e1s + 2*e2s - suma

         print*, e1s, e2s, ET_new, ET-ET_new
       end do

       end program