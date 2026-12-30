# development log

for this project i wanted to simulate a chemical engineering problem / system ive heard about in my chemical engineering fundamentals class

## process

1. built 130 wafer test to ensure numbers match up with the paper
2. added the input for wafer and diameter
3. added scipy minimize to optimize the temperature profile and the linear ramp while keeping it below 650 C
4. added tracking over 10 minutes for thickness, sih4 mol % tracking, a 0 to 18 K/m ramp slope tradeoff sweep, and the 2x2 matplotlib grpahs saved as results.png
5. finished making readme, ai_usage, and cleaned main.py

## difficulties and solutions

- unit mismatch between variables and equations -> recounted every constant and made sure to keep track of constants (ppa in Pa, correct R, patm in atm)
- gas expansion along the tube because each mole of SiH4 consumed forms two moles of H2, so total molar flow is not constant -> updating fh2 and ftot in reaction rate before using partial pressure
- solver stepping past wafer gaps -> added max_step=gap to solve_ivp
- optimizer dropping the temperature to zero growth when all three zones were left unpinned -> pinned zone 1 and inlet to 882.3K
- keeping temperatures inside limits because the optimize function is unconstrained -> added Tmin and Tmax and also a penalty that returns 1000 so the Nelder-Mead function rejects it
- code and plot cleanup -> fixed typos and such, removed useless variables

## methods to solve problems

- debug and find out the problem / read the documentation
- reload the last save and find out what changed
- asking ai to debug and also thoroughly explain the problem

## original work vs reference

referenced from Setalvad et al. (1989):
- original reactor conditions (reactor geometry, gas split)
- Langmuir-Hinshelwood and Arrhenius kinetic constants and equations
- the temperatures for the initial 3 zone temperature test (882.3, 884.3, 886.3)

written and developed for this project (no reference):
- functions to calculate in main.py (zonetemp, gettemp, rxnrate, balance, runreactor, loss3zone, ramploss)
- Nelder-Mead optimization for both 3 zone and continuous linear ramp profiles
- nwafer and dwafer input

ai made:
- initial flowchart
- 0 to 18 K/m ramp slope tradeoff sweep
- formatting for 2x2 matplotlib figure (results.png)

