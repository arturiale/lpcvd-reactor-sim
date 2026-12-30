import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
import matplotlib.pyplot as plt

R = 8.314
csi = 2330 / 0.028085       #molar density of si

#reactor stuff
L = 0.625       #m
dtube = 0.12        #m
gap = 0.0048        #spacing between wafer (m)
nwafer = int(input("number of wafers (default 130): ") or 130)
if nwafer < 3:
    raise ValueError("atleast 3 wafers are required")
dwafer = float(input("wafer diameter in m (default 0.100, < 0.12): ") or 0.100)
if not (0 < dwafer < dtube):
    raise ValueError(f"diameter of wafer must be smaller than diameter of tube ({dtube})")



flowarea = math.pi*((dtube/2)**2 - (dwafer/2)**2)
surfarea = (2*math.pi*(dwafer/2)**2)/gap + math.pi*dtube

#operating conditions
T = 880.0   #K inlet temp
Tmin = 300.0    #K
Tmax = 923.15   #K
ptorr = 0.53
ppa = ptorr*133.322
deptime = 10
patm = ptorr / 760.0
vin = 30.0  #m/s at reactor cond (0.53 torr, 880K)

#flow rates
ftotin = (ppa*vin*flowarea)/(R*T)
fsih4in = 0.10*ftotin
fh2in = 0.90*ftotin

def zonetemp(z, tzones):
    if z < L/3:
        return tzones[0]
    elif z < 2*L/3:
        return tzones[1]
    return tzones[2]

def gettemp(z, tzones, slope):
    if slope is not None:
        return tzones[0] + slope*z
    return zonetemp(z, tzones)

def rxnrate(fsih4, temp):
    fsih4 = max(fsih4, 0.0)
    fh2 = fh2in+2 *(fsih4in -fsih4)
    ftot = fsih4+fh2

    psih4 = patm*(fsih4 / ftot)
    ph2 = patm*(fh2 / ftot)

    k1 = 1.6e9*math.exp(-18500/temp)
    denom = 1+60*math.sqrt(ph2) + 7e4 * psih4
    return (k1 * psih4) / denom, (fsih4 / ftot) * 100

def balance(z, y, tzones, slope):
    r, pct = rxnrate(y[0], gettemp(z,tzones, slope))
    return [-r * surfarea]

def runreactor(tzones, slope=None):
    pos = np.linspace(0, L, nwafer)
    sol = solve_ivp(balance, (0, L), [fsih4in], args=(tzones, slope), t_eval=pos, max_step=gap)

    growth = []
    thick = []
    temps = []
    sih4pct = []
    for z, f in zip(pos, sol.y[0]):
        temp = gettemp(z, tzones, slope)
        r, pct = rxnrate(f, temp)
        g = (r / csi) * 1e10 * 60
        growth.append(g)
        thick.append(g * deptime)
        temps.append(temp - 273.15)
        sih4pct.append(pct)

    var = (max(growth)-min(growth))/max(growth)*100
    return growth, thick, temps, sih4pct, var

basegrowth, basethick, basetemp, basesih4, basevar = runreactor([T, T, T])
stagedgrowth, stagedthick, stagedtemp, stagedsih4, stagedvar = runreactor([882.3, 884.3, 886.3])

def loss3zone(d):
    tz = [882.3, 882.3 + d[0], 882.3 + d[1]]
    if max(tz) > Tmax or min(tz) < Tmin:
        return 1000
    t1, t2, t3, t4, v = runreactor(tz)
    return v

def ramploss(s):
    tend = 882.3 + s[0]*L
    if tend > Tmax or tend < Tmin:
        return 1000
    t1, t2, t3, t4, v = runreactor([882.3], slope=s[0])
    return v

res3 = minimize(loss3zone, [2.0, 4.0], method='Nelder-Mead')
topt = [882.3, 882.3 + res3.x[0], 882.3 + res3.x[1]]
optgrowth, optthick, opttemp, optsih4, optvar = runreactor(topt)

resr = minimize(ramploss, [6.0], method='Nelder-Mead')
slopeopt = resr.x[0]
rampgrowth, rampthick, ramptemp, rampsih4, rampvar = runreactor([882.3], slope=slopeopt)

print('')
print(f'baseline: {basegrowth[0]:.2f} to {basegrowth[-1]:.2f} A/min ({basethick[0]:.1f} to {basethick[-1]:.1f} A), variation: {basevar:.2f}%')
print('')
print(f'3 zone non optimized, max: {max(stagedgrowth):.2f} A/min, min: {min(stagedgrowth):.2f} A/min ({min(stagedthick):.1f}-{max(stagedthick):.1f} A), variation: {stagedvar:.2f}%')
print('')
print(f'3 zone optimized: {topt[0]:.2f} K / {topt[1]:.2f} K / {topt[2]:.2f} K, max: {max(optgrowth):.2f}, min: {min(optgrowth):.2f}, ({min(optthick):.1f}-{max(optthick):.1f} A), var: {optvar:.2f}%')
print('')
print(f'linear ramp: 882.30 to {882.3 + slopeopt*L:.2f} K (slope {slopeopt:.2f} K/m), {min(rampthick):.1f}-{max(rampthick):.1f} A, var: {rampvar:.2f}%')

slopes = np.linspace(0, 18, 19)
sweepvar = []
sweepmean = []
for s in slopes:
    g, th, tp, pct, v = runreactor([882.3], slope=s)
    sweepvar.append(v)
    sweepmean.append(np.mean(th))

wafernums = range(1, nwafer + 1)
plt.figure(figsize=(10, 7))

plt.subplot(2, 2, 1)
plt.plot(wafernums, basethick, label=f"baseline 880 K ({basevar:.1f}%)")
plt.plot(wafernums, stagedthick, label=f"3 zone paper ({stagedvar:.1f}%)")
plt.plot(wafernums, optthick, label=f"3 zone opt ({optvar:.1f}%)")
plt.plot(wafernums, rampthick, label=f"linear ramp ({rampvar:.1f}%)")
plt.xlabel("wafer number")
plt.ylabel("thickness (A)")
plt.title(f"film thickness ({deptime} min)")
plt.legend(fontsize=8)
plt.grid(True)

plt.subplot(2, 2, 2)
plt.plot(wafernums, basesih4, label="baseline")
plt.plot(wafernums, stagedsih4, label="3 zone paper")
plt.plot(wafernums, optsih4, label="3 zone opt")
plt.plot(wafernums, rampsih4, label="linear ramp")
plt.xlabel("wafer number")
plt.ylabel("SiH4 (mol %)")
plt.title("SiH4 concentration")
plt.legend(fontsize=8)
plt.grid(True)

plt.subplot(2, 2, 3)
plt.plot(wafernums, basetemp, label="baseline")
plt.plot(wafernums, stagedtemp, label="3 zone paper")
plt.plot(wafernums, opttemp, label="3 zone opt")
plt.plot(wafernums, ramptemp, label="linear ramp")
plt.axhline(650, color="r", linestyle="--", label="650 C limit")
plt.xlabel("wafer number")
plt.ylabel("temp (C)")
plt.title("temperature profile")
plt.legend(fontsize=8)
plt.grid(True)

ax1 = plt.subplot(2, 2, 4)
ax1.plot(slopes, sweepvar, label="variation (%)")
ax1.axvline(slopeopt, color="gray", linestyle=":", label=f"opt slope ({slopeopt:.1f})")
ax1.set_xlabel("slope (K/m)")
ax1.set_ylabel("variation (%)")
ax1.set_title("ramp slope tradeoff")
ax1.legend(loc="upper center", fontsize=8)
ax1.grid(True)

ax2 = ax1.twinx()
ax2.plot(slopes, sweepmean, color="orange", label="mean thickness (A)")
ax2.set_ylabel("mean thickness (A)")
ax2.legend(loc="lower right", fontsize=8)

plt.tight_layout()
plt.savefig("results.png", dpi=150)
plt.show()