import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
import matplotlib as mpl

myMap = plt.get_cmap('YlGnBu')

col=np.array([0.2,0.4,0.6,0.8,1])

def simuf(x_0,T,N,f): 
    sol = solve_ivp(f, [0,T], x_0, method='RK45',dense_output=True)
    t = np.linspace(0,T,N+1)
    z = sol.sol(t)
    return z

def f_iniL(t,x):
    A1=L_ini/K_D1
    
    k21=k_r21/k_off1
    k31=k_r31/k_off1
    
    kint=k_int/k_off1
    
    return np.array([k_off1*(-A1*x[0]+x[1]+k21*x[2]+k31*x[3]), 
                     k_off1*(-(kint+1)*x[1]+A1*x[0]), 
                     k_off1*((1-a)*kint*x[1]-k21*x[2]), 
                     k_off1*(a*kint*x[1]-k31*x[3]), 
                     k_1plus*x[1]-k_1moins*x[4],
                     k_2plus*x[2]-k_2moins*x[5], 
                     k_3plus*x[3]-k_3moins*x[6], 
                     ])
    
vecteur_a=[0.4, 0.8]  

T_h=15000
T=T_h*60
N=10000
t = np.linspace(0,T,N+1)

vect_legend=['NR', 'iPRC2']
vect_color=['b','r']

L_ini=10**(-8)
R_ini=10**(-10)

k_int=5*10**(-4)

k_off1=10**(-7)
K_D1=10**(-9)

k_r21=4*10**(-6)
k_r31=5*10**(-6)

k_1plus=3*10**(2)
k_1moins=10**(-1)
k_2plus=2*10**(2)
k_2moins=10**(-1)
k_3plus=10**(2)
k_3moins=10**(-1)

x_iniL=np.array([R_ini,0,0,0,0,0,0])
x_iniL=x_iniL/R_ini
X=[]
VEE=[]
EE=[]
R1=[]
LR1=[]
S=[]
for i in range(len(vecteur_a)):
    a=vecteur_a[i] 
    xL=simuf(x_iniL,T,N,f_iniL)
    X.append((xL[4]+xL[5]+xL[6]))
    VEE.append(xL[2])
    EE.append(xL[3])

    R1.append(xL[0])
    LR1.append(xL[1])


plt.figure(1,figsize=(22,5))

plt.subplot(1,3,1)

plt.ylabel('cAMP',fontsize = 15)
plt.xlabel('Time (min)',fontsize = 15)
for i in range(len(vecteur_a)): 
    plt.plot(t/T_h,X[i]*100/np.max(X), label='AMP a='+str(vecteur_a[i]), color=vect_color[i])
plt.legend(vect_legend, fontsize = 15)

plt.subplot(1,3,2)
plt.ylabel('FSHR in EE (induced BRET)',fontsize = 15)

plt.xlabel('Time (min)',fontsize = 15)

for i in range(len(vecteur_a)): 
    plt.plot(t/T_h,EE[i], label='EE='+str(vecteur_a[i]), color=vect_color[i])

plt.subplot(1,3,3)
plt.ylabel('FSHR internalization (induced BRET)',fontsize = 15)

plt.xlabel('Time (min)',fontsize = 15)

for i in range(len(vecteur_a)): 
    plt.plot(t/T_h,LR1[i]+R1[i]-1, label='EE='+str(vecteur_a[i]), color=vect_color[i])
plt.savefig('figure_simulation_ODE_py.png', dpi=300)