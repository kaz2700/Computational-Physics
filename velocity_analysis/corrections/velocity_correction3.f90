       program tema2dia1
       implicit none 
       integer i,j,N,Nini,Nfin,x,y, dir,cuenta, suma_r
       integer longitud, NSamp, suma_x,suma_y, r
       real*8 sigma,mu, pi,valores_r
       real*8 minimo, minimos, w_x
       parameter(N=200, NSamp=20000)
       parameter(pi=4*atan(1.d0))
       parameter(sigma=0.1d0,mu=0.d0) !mu es 0 para w_x, asi esta centrada en 0, 
       dimension suma_x(-NSamp:NSamp)  !!!!!! debe ser -N:N
       dimension suma_y(-NSamp:NSamp)
       dimension suma_r(1:NSamp)      !!!!!! hasta N...
       dimension valores_r(1:NSamp)
       dimension minimos(1:NSamp)
       dimension w_x(-NSamp:NSamp)

       call SRAND(425)   !!!!!!  este generador es malo...


       do i = -NSamp, NSamp
         suma_x(i)=0
         suma_y(i)=0
         if (i .GT. 0) then
           suma_r(i)=0
         end if
       end do
       
       do i=1, NSamp !i es el numero de samples para cada N
         x=0
         y=0
         do j=1,N
           !Inicio calculo direccion
           dir=int(4*RAND(0)) 
           select case(dir)
             case(0)
             y = y + 1
             case(1)
             x = x + 1
             case(2)
             y = y - 1
             case(3)
             x = x - 1
           end select
          end do

         suma_x(x)=suma_x(x) + 1
         suma_y(y)=suma_y(y) + 1
         r=int(sqrt(FLOAT(x**2+y**2)))   !!!!!!  los exponentes deben ser enteros
         suma_r(r)= suma_r(r) + 1
       end do

       open(1,file='w_x--w_y.dat')
         do i = -200, 200 !i es x
           write(1,*)i,FLOAT(suma_x(i))/NSamp,FLOAT(suma_y(i))/NSamp
         end do
       close(1)

       open(2, file='w_x.dat')   !!!!!!  esto es bastante inutil
         do i = -NSamp, NSamp
           w_x(i) = 1/sqrt(2.d0*pi*sigma**2.d0) *
     &     exp(-(i-mu)**2.d0/(2.d0*sigma**2.d0))
           write(2, *)i, w_x(i)/NSamp
         end do
       close(2)
       
       open(3, file='w_r.dat')
         do i = 1, NSamp
           write(3,*)i,FLOAT(suma_r(i))/NSamp   !!!!!!  sin dividir por el tamano del bin
           suma_r(i) = 0
         end do
       close(3)
       end program
       
       
