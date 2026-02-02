       program prac12
       implicit none
       integer N_time, N_freq, i, j, N_lim, N_freq2
       real*8 g, dt, t_max, time, a, df, f_max, freq
       real*8 fmax_calculado
       real*8 fourier_re, fourier_im, pi, w, g2Re, g2Im
       parameter(a=3.d0/2.d0, pi = 4 * ATAN(1.d0))
       parameter(dt = 1.d-1, t_max = 10.d0)
       parameter(N_time = int(t_max/dt))
       parameter(df = 1.d-3, f_max = 1.d0)
       parameter(N_freq = int(f_max/df))
       dimension fourier_re(-N_freq:N_freq), fourier_im(-N_freq:N_freq)
       dimension g(0:N_time), g2Re(-N_time:N_time), g2Im(-N_time:N_time)

       real*8 integral1, integral2
       
       open(1, file="g.dat")
       do i = 0, N_time
         time = i * dt
         g(i) = time**3 * exp(-a * time)
         write(1, *)time, g(i)
       end do
       close(1)

       open(2, file="fourier.dat")

       do j = -N_freq, N_freq
         freq = j * df
         w = 2 * pi * freq
         fourier_re(j) = 0.d0
         fourier_im(j) = 0.d0
         do i = 0, N_time
           time = i * dt

           fourier_re(j) = fourier_re(j) + 
     &     g(i) * cos(-w * time) * dt

           fourier_im(j) = fourier_im(j) +
     &      g(i) * sin(-w * time) * dt
         end do


         write(2, *)freq, fourier_re(j), fourier_im(j)
       end do

       close(2)

       integral1 = 0
       do i=0, N_time
         integral1 = integral1 + g(i)**2 * dt
       end do
       open(3, file="energia_perdida.dat")
       N_lim = int(0.1/df)
       do while (integral2/integral1.LT.0.97)
         integral2 = 0
         do j=-N_lim, N_lim
           integral2 = integral2 + 
     &                 (fourier_re(j)**2 + fourier_im(j)**2) * df
         end do
         fmax_calculado = N_lim*df
         write(3,*)fmax_calculado, 1 - integral2/integral1
         N_lim = N_lim + int(0.01/df)
       end do
       close(3)

       open(4, file="g2.dat")
       do i = 0, N_time
         time = i * dt
         g2Re(i) = 0.d0
         g2Im(i) = 0.d0
         N_freq2 = fmax_calculado/df
         do j = -N_freq2, N_freq2
           freq = j * df
           w = 2 * pi * freq
           g2Re(i) = g2Re(i) + 
     &               fourier_re(j) * cos(w * time) * df -
     &               fourier_im(j) * sin(w * time) * df

           g2Im(i) = g2Im(i) + 
     &               fourier_re(j) * sin(w * time) * df +
     &               fourier_im(j) * cos(w * time) * df
         end do
         write(4, *)time, g2Re(i), g2Im(i)
       end do
       close(4)




       end program