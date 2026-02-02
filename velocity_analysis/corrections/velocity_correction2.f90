       program tema2dia2
       implicit none 
       integer i,j,N,Nini,Nfin,x,y, dir, dir_anterior
       integer longitud,  NSamp
       real*8 suma_x, suma_y, vm_x, vm_y
       parameter(Nini=5,Nfin=150, NSamp=200)
       
       dir_anterior = 10
       
       open(10,file='NSamp20000.dat')
         do N=Nini,Nfin, 5 !N es el numero de pasos para formar el polymero
         suma_x=0.d0
         suma_y=0.d0
           do i=1, NSamp !i es el numero de samples para cada N
             call SRAND(i)
             x=0
             y=0
             do j=1,N !N es el numero de pasos del polymero
          
           !inicio calculo direcion
  10        continue
           dir=int(4*RAND(0))
           
           if(abs(dir-dir_anterior).eq.2) then  !!!!!!  esto desperdicia intentos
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
           
           
           
         ! write(10,*)N,i,x,y, dir, dir_anterior
          dir_anterior = dir
         !fin calculo direccion
          end do
          
          suma_x = suma_x + x**2            
         suma_y = suma_y + y**2
         end do
         vm_x=suma_x/NSamp
         vm_y=suma_y/NSamp
         write(10,*)N,vm_x, vm_y
       end do
       
       
       close(10)

       
       end program
       
       
