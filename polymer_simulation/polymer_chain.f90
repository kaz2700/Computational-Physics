       program dia2
       implicit none
       integer i, j, NSamp, dir, Nini, Nfin, pasos
       integer x, y, previous_dir
       real*8 suma_x2, suma_y2
       parameter(NSamp=200, Nini = 5, Nfin=150)

       CALL SRAND(420)
       open(1, file="Nesperado2.dat")
       
       do pasos = Nini, Nfin, 5
         suma_x2 = 0.d0
         suma_y2 = 0.d0
         do i=1, NSamp !Numero de samples para cada numero de pasos
           x = 0
           y = 0
           previous_dir = 10
           do j = 1, pasos
10           continue
             dir = int(4 * RAND(0))
             if (abs(dir-previous_dir).eq.2) then !si la direccion es opuesta a la anterior
               goto 10
             end if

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
               previous_dir = dir
           end do
           suma_x2 = suma_x2 + x**2
           suma_y2 = suma_y2 + y**2
         end do
         print*, pasos, suma_x2/NSamp
         write(1, *)pasos, suma_x2/NSamp, suma_y2/NSamp
       end do
       close(1)





       end program