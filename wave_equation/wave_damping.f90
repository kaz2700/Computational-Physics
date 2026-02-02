       program parte1
       implicit none
       integer i, j, N, Ntemp
       real*8 L, mu, Tension, u, dx, dt, v, tmax, pi, sigma, x
       real*8 u_next, u_prev, dudt, alpha

       parameter( L=2.d0, mu=3.d-3, Tension=6.d0 )
       parameter( v=sqrt(Tension/mu), N = 100, dx = L/N )
       parameter( dt = dx / (2*v), alpha = v * dt / dx)
       parameter( tmax = 5.d0, pi = 4.d0*ATAN(1.d0), sigma = 0.4d0 )
       parameter(Ntemp = tmax/dt)


       dimension u(0:N)
       dimension u_prev(0:N)
       dimension u_next(0:N)
       dimension dudt(0:N)

C      u tiene 3 componentes temporales, la "anterior" y la "siguiente"     

C      INICIALIZAR

       do i = 0, N
         u(i) = 0.d0
         u_prev(i) = 0.d0
         u_next(i) = 0.d0
       end do

C      VALORES INICIALES

       do i = 0, N
         x = i * dx
         u(i) = 1/sqrt(pi) * 
     &    exp( -( (x - L/2)/sigma )**2.d0 )
       end do

       do i = 1, N
         dudt(i) = 0
       end do

C      CONDICIONES CONTORNO NEUMANN (para u)

       u(0) = u(1)
       u(N) = u(N-1)

C      DEFINIR u(t=-1)

       do i = 1, N-1
         u_prev(i) = u(i) - dudt(i)*dt + 
     &     0.5d0 * alpha**2 * 
     &     ( u(i+1) - 2 * u(i) + u(i-1) )
       end do

C      CONDICIONES CONTORNO NEUMANN (para u prev)

       u_prev(0) = u_prev(1)
       u_prev(N) = u_prev(N-1)

C      SOLUCION PROBLEMA       

       open(1, file="u.dat")
       do j = 1, Ntemp
         do i = 1, N-1
           u_next(i) = 2.d0 * u(i) - u_prev(i) + 
     &      alpha**2.d0 * ( u(i+1) - 2.d0 * u(i) + u(i-1) )
         end do

!        CONDICIONES CONTORNO

         u_next(0) = u_next(1)
         u_next(N) = u_next(N-1)
   
!        ACTUALIZAR COMPONENTE TEMPORAL

         do i = 0, N
           u_prev(i) = u(i)
           u(i) = u_next(i)
         end do

C        WRITE CADA 100 ITERACIONES LA u(i)

         if (MOD(j, 100).eq.0)then
           do i = 0, N
             write(1, *)j*dt, i * dx, u(i)
           end do
         end if
       end do
       close(1)





       end program