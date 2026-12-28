import math
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt

R = 8.314
csi =2330 / 0.028085           #molar density

#reactor stuff
L =0.625                       #m
nwafer =130
dtube =0.12                    #m
dwafer =0.100                  #m
gap =0.0048                    #spacing between wafer

flowarea = math.pi*((dtube/2)**2 - (dwafer/2)**2)
surfarea = (2*math.pi*(dwafer/2)**2)/gap + math.pi*dtube

#operating conditions
T = 880.0                       #K
ptorr = 0.53
ppa = ptorr*133.322
patm = ptorr / 760.0
vin = 30.0                      #m/s at reactor cond (0.53 torr, 880K)

ftotin = (ppa*vin*flowarea)/(R*T)
fsih4in = 0.10*ftotin
fh2in = 0.90*ftotin

def rxn_rate(fsih4, temp):
    fsiih4 = max(fsih4, 0.0)
    fh2 = fh2in+2 *(fsih4in -fsih4)
    ftot = fsih4+fh2
    psih4 = patm*(fsih4 / ftot)
    ph2 = patm*(fh2 / ftot)
    k1 = 1.6e9*math.exp(-18500/temp)
    denom = 1+60*math.sqrt(ph2) + 7e4 * psih4
    return (k1 * psih4) / denom

def balance(z, y):
    r = rxn_rate(y[0], T)
    return [-r * surfarea]

positions = np.linspace(0, L, nwafer)
sol = solve_ivp(balance, (0, L), [fsih4in], t_eval=positions)

growth = []
for f in sol.y[0]:
    r = rxn_rate(f, T)
    growth.append((r / csi) * 1e10 * 60)

print(f"Wafer 1: {growth[0]:.2f} A/min")
print(f"Wafer {nwafer}: {growth[-1]:.2f} A/min")

wafer_nums = range(1, nwafer + 1)
plt.plot(wafer_nums, growth)
plt.xlabel("Wafer Number")
plt.ylabel("Growth Rate (Å/min)")
plt.title("Isothermal Baseline (T = 880 K)")
plt.grid(True)
plt.show()