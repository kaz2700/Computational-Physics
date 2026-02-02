set terminal gif animate delay 10
set output 'waves.gif'
set xrange [0:2]
set yrange [-1.0:1]
set xlabel 'x (m)'
set title 'Waves on a string'
tmax=5.0
dt=1.0e-4
nskip=500
nframes=int(tmax/dt/nskip)

do for [i=1:nframes] {
  plot 'u.dat' using 2:3 every ::(i-1)*101+1::i*(101) w p title sprintf('t = %f',i*dt*nskip)
}

