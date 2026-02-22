import numpy as np
import matplotlib.pyplot as plt
# Hava dirençli ortamda serbest düşen bir cisim

g = 9.81
hd = 1.225
cd = 0.75
A = 0.01
m = 1
k =(hd*cd*A)/(2*m)


dt =0.001
t_max = 100
N=int(t_max/dt)

t= np.zeros(N)
v=np.zeros(N)
h = np.zeros(N)
t = [0]
v = [0]
h = [1000]

#euler yöntemi
while h[-1] > 0:
    v_new = v[-1] + dt*(-g - k*v[-1]*abs(v[-1]))
    h_new = h[-1] + dt*v[-1]
    t_new = t[-1] + dt

    v.append(v_new)
    h.append(h_new)
    t.append(t_new)
# grafik hız zaman

plt.plot(t,v)
plt.xlabel("Zaman (s)")
plt.ylabel("Hız (m/s)")
plt.title("Euler Metodu ile Hava Dirençli Düşüş")
plt.show()

# grafik irtifa zaman
plt.figure()
plt.plot(t,h)
plt.xlabel("Zaman (s)")
plt.ylabel("İrtifa (m)")
plt.title("Euler Metodu ile Hava Dirençli Düşüş")
plt.show()

#runge kutta yöntemi

while h[-1] > 0:

    # Mevcut değerler
    v_n = v[-1]
    h_n = h[-1]

    # k1
    k1_v = -g - k*v_n*abs(v_n)
    k1_h = v_n

    # k2
    v_temp = v_n + 0.5*dt*k1_v
    k2_v = -g - k*v_temp*abs(v_temp)
    k2_h = v_n + 0.5*dt*k1_v

    # k3
    v_temp = v_n + 0.5*dt*k2_v
    k3_v = -g - k*v_temp*abs(v_temp)
    k3_h = v_n + 0.5*dt*k2_v

    # k4
    v_temp = v_n + dt*k3_v
    k4_v = -g - k*v_temp*abs(v_temp)
    k4_h = v_n + dt*k3_v

    # Güncelleme
    v_new = v_n + (dt/6)*(k1_v + 2*k2_v + 2*k3_v + k4_v)
    h_new = h_n + (dt/6)*(k1_h + 2*k2_h + 2*k3_h + k4_h)

    t.append(t[-1] + dt)
    v.append(v_new)
    h.append(h_new)

# Grafikler
plt.figure()
plt.plot(t, v)
plt.xlabel("Zaman (s)")
plt.ylabel("Hız (m/s)")
plt.title("RK4 - Hız")
plt.show()

plt.figure()
plt.plot(t, h)
plt.xlabel("Zaman (s)")
plt.ylabel("İrtifa (m)")
plt.title("RK4 - İrtifa")
plt.show()