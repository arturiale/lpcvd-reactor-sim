# lpcvd-reactor-sim

1d reactor simulation of a silane LPCVD reactor furnace based on a paper by Setalvad et al. (1989)

## purpose

in an LPCVD reactor furnace, silane gas decomposes along a heated tube while hydrogen builds up as a byproduct. by the time the gas reaches the last few wafers, the hydrogen gas and depletion of the silane gas reduces the deposition rate and film thickness of the silicon on the wafer will be unstable.

this program attempts to solve this problem by simulating the tube and comparing temperature zones across it:
- solving depletion and buildup using 'scipy.integrate.solve_ivp'
- calculates growth rate (A/min) and film thickness (A) over 10 minutes of deposition
- lets the user change the amount of wafers and the diameter of wafers and adjusts reactor conditions accordingly
- compares the baseline (880K), paper's 3 zone profile (882.3/884.3/886.3) K, optimized 3 zone profile, optimized linear temperature ramp
- ensures the temperature stays below the critical 650 C (923.15 K) temperature point using scipy.optimize.minimize 

## principles and theory

silane (SiH4) decomposes thermally into solid silicon (Si) and hydrogen gas (2H2),
- SiH4(g) -> Si(s) + 2 H2(g)

each mole of SiH4 consumed produces two moles of hydrogen gas, increasing total molar flow rate along the reactor
- fh2(z)  = fh2,in + 2 * (fsih4,in - fsih4(z))
- ftot(z) = fsih4(z) + fh2(z)

we then count partial pressure of each gas molecule (SiH4) and (H2) to account for gas expansion
- psih4 = patm * (fsih4 / ftot)
- ph2   = patm * (fh2 / ftot)

surface reaction: the deposition rate of silicon uses a Langmuir-Hinshelwood rate law with Arrhenius temperature dependencies 
- k1(T) = 1.6 × 10^9 * exp(-18500 / T)
- r(fsih4, T) = (k1(T) * psih4) / (1 + 60 * sqrt(ph2) + 7 × 10^4 * psih4)

mass balance, film thickness, and uniformity:
- assuming steady state, reaction on both wafer faces and inner tube wall aswell
- dfsih4 / dz = -r(fsih4, T(z)) * surfarea

the flow area and reactive surface area per unit tube length:
- flowarea = pi * ((dtube / 2)^2 - (dwafer / 2)^2)
- surfarea = (2 * pi * (dwafer / 2)^2) / gap + pi * dtube

inlet molar flow comes from ideal gas law at reactor conditions:
- ftotin = (ppa * vin * flowarea) / (R * T)
- fsih4in = 0.10 * ftotin
- fh2in = 0.90 * ftotin

growth rate (A/min), film thickness (A) for deposition time, and variation (%) are:
- growth = (r / csi) * 10^10 * 60
- thick = growth * deptime
- var = ((max(growth) - min(growth)) / max(growth)) * 100
- (since deposition time is the same for every wafer, thickness variation and growth rate variation are equal.)

splitting the temperature zones:
- 3-zone step profile (split at L/3 and 2L/3)
- linear ramp: T(z) = 882.3 + slope * z (kept between 300 K and 923.15 K)

## installation and usage

- enviroment: python 3.x
- required packages: numpy, scipy, matplotlib, (built-in math)

- install packages:
pip install numpy scipy matplotlib

- run script:
python main.py

at startup, enter to use default numbers from the paper, or enter custom values
- number of wafers (def: 130), must be >= 3
- wafer diameter in meters (def: 0.1), must be between 0 and 0.12 m 

## results and execution

output with default numbers:
baseline: 81.00 to 72.14 A/min, variation: 10.93%

3 zone non optimized, max: 86.85 A/min, min: 82.53 A/min, variation: 4.98%

3 zone optimized: 882.30 K/ 883.49 K/ 885.63 K, max: 85.56, min: 81.38, var: 4.88%

linear ramp: 882.30 to 887.97 K (slope 9.07 K/m), var: 0.85%

![results](results.png)

the plot above shows:
- film thickness over 10 mins
- SiH4 concentration: silane depletion along the tube (mol %)
- ramp slope tradeoff: sweeps slopes from 0 to 18 K/m starting at 882.3 K, plotting variation (%) against mean thickness (A) with dotted line at the optimal slope (9.1 K/m)
- temperature profile: compares all cases against the temp limit

## architecture

everything is in main.py
- constants and inputs:
- R = 8.314 J/(mol*K) (gas constant)
- csi = 2330 / 0.028085 (~82962 mol/m^3, molar density of solid si)
- L = 0.625 m (reactor length)
- dtube = 0.12 m (inner tube diameter)
- gap = 0.0048 m (wafer spacing)
- nwafer = user input >= 3 (default = 130)
- dwafer = 0 < user input < 0.12 (default = 0.10)
- T = 880.0 K (baseline / inlet temp)
- Tmin = 300.0 K (min temp limit)
- Tmax = 923.15 K (max temp limit)
- deptime = 10.0 minutes
- ptorr = 0.53 torr (ppa = 70.66 Pa, patm = 6.97e-4 atm)
- vin = 30.0 m/s (calibrated at 0.53 torr, 880 K)
- zonetemp(z, tzones): returns T1, T2, or T3 based on L/3 and 2L/3 cutoffs
- gettemp(z, tzones, slope): picks linear ramp if slope is given, if not call zonetemp()
- rxnrate(fsih4, temp): computes deposition rate, partial pressure, sih4 mol % and k1(T)
- balance(z, y, tzones, slope): returns [-r*surfarea] for solve_ivp
- runreactor(tzones, slope=None): solves the differential equation from 0 to L and returns growth rate, thickness, temperature,  sih4 %, and variation 
- loss3zone(d): Nelder-Mead optimization with zone 1 pinned at 882.3 K, offsets [d1, d2] and checks whether they go outside [300 K, 923.15 K] the temperature limit and if so it returns 1000 so the Nelder-Mead function rejects it
- ramploss(s):  Nelder-Mead optimization with inlet pinned at 882.3 K and slope s[0], and checks whether they go outside the temperature limit aswell and if so it returns 1000 so the Nelder-Mead function rejects it

## references

literature: 
- Setalvad et al. (1989) - Optimization of a Low-Pressure Chemical Vapor Deposition Reactor for the Deposition of Thin Films (https://pubs.acs.org/iecred/article/28/8/1162/1012068/Optimization-of-a-low-pressure-chemical-vapor)

libraries / documentation:
- NumPy 
- SciPy
- Matplotlib
- Python 3 library (math)
