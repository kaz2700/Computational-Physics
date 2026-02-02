       program dia2
       implicit none
       integer i, j, NSamp, dir, Nini, Nfin, pasos
       integer x, y, wx, wy, wr, r
       real*8 rtemp
       parameter(NSamp=20000, pasos=200)
       dimension wx(-pasos:pasos), wy(-pasos:pasos)
       dimension wr(0:pasos)

       CALL SRAND(420)
       open(1, file="w.dat")
         wx = 0
         wy = 0
         wr = 0
         do i=1, NSamp !Numero de samples para cada numero de pasos
           x = 0
           y = 0
           do j = 1, pasos
             dir = int(4 * RAND(0))
             select case(dir)
               case(0)
                 y = y + 1
               case(1)
                 x = x + 1
               case(2)
               y = y - 1
               case(3)
                 x = x - 1
               case default
                 print*, 'aqui pasa algo malo'
               end select
           end do
           wx(x) = wx(x) + 1
           wy(y) = wy(y) + 1

           r = int(sqrt(float(x**2+y**2)))
           wr(r) = wr(r) + 1
           print*, r, wr(r)
         end do

       do i = -pasos, pasos
         rtemp = 0.d0
         if (i.ge.0)then
           rtemp = FLOAT(wr(i))/FLOAT(NSamp)
         end if
         write(1, *)i, FLOAT(wx(i))/FLOAT(NSamp),
     &                 FLOAT(wy(i))/FLOAT(NSamp),
     &                 rtemp
       end do
       close(1)




       end program

C       Para ajustar a la expresion
C       copiar este codigo en gnuplot
C
C       sigma = sqrt(200/2)      # N = 200 steps
C       mu = 0
C       omega_theory(x) = 1.0/(sqrt(2*pi)*sigma) * exp( - (x-mu)**2/(2*sigma**2) )
C
C
C
C       plot "w.dat" using 1:2 with lines title "omega_x", \
C       omega_theory(x) with lines lw 2 lc rgb "red" title "theory"
