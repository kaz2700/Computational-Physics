       program dia1
       implicit none

       real*8 pi
       parameter(pi = 4 * ATAN(1.d0))

       integer N, i, j
       real*8 time, dt
       real*8 velocidad, v_med, v_sec, sec_steps
       parameter(N=10**6)
       parameter(v_sec = 1.0d-11, dt = 1.0d-14)
       parameter(sec_steps = v_sec/dt)
       dimension velocidad(N)

       integer N_Rxx
       real*8 Rxx
       parameter(N_Rxx = int(5.0d-12/dt))
       dimension Rxx(N_Rxx)

       integer N_Sxx
       real*8 f_max, df, Sxx, freq
       parameter(f_max = 5.d12, df = 1.d10)
       parameter(N_Sxx = int(f_max/df))
       dimension Sxx(N_Sxx) 

C      PARTE 1

       open(1, file="Velocidades.dat")
       open(2, file="Secuencia.dat")
         v_med = 0
         do i = 1,N
           time = (i-1) * dt
           read(1, *)velocidad(i)

           if (i.LE.int(sec_steps))then
             write(2, *)time, velocidad(i)
           end if

           v_med = v_med + velocidad(i)
         end do  
         v_med = v_med/N
         !print*, v_med
       close(2)
       close(1)


C      PARTE 2

       open(3, file="Rxx.dat")
         do i = 1,N_Rxx
         
           Rxx(i) = 0
           do j = 1, N - N_Rxx
             Rxx(i) = Rxx(i) + 
     &                (velocidad(j) - v_med) * 
     &                (velocidad(j+i) - v_med) * dt
           end do
           Rxx(i) = (1.d-10) * Rxx(i) / (N * dt)
         
           write(3, *)i*dt, Rxx(i)

         end do
       close(3)

C PARTE 3

       open(4, file="Sxx.dat")
         do i = 1, N_Sxx
           freq = (i-1) * df

           Sxx(i) = 0
           do j = 1, N_Rxx
             time = (j-1) * dt
             Sxx(i) = Sxx(i) + 4 * 1.d14 *
     &                Rxx(j) * cos(2 * pi * freq * time) * dt
           end do

           write(4, *)freq, Sxx(i)
         end do
       close(4)

       end program