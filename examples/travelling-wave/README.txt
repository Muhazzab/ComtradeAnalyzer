Simulated local / remote travelling-wave fault records (sheet SN 53.4), COMTRADE 1999 ASCII, 200 kHz, 120 ms (fault at 50 ms).
Line: 100 km, 132 kV, Z1 = 0.03 + j0.30 ohm/km, Z0 = 0.10 + j1.00 ohm/km (primary), VT 132000/110, CT 1200/1.
Wave velocity 294 km/ms (aerial mode), 270 km/ms (ground mode). Both ends GPS synchronised: same start time; the CFG trigger
time is the first wave's arrival at that end. Distances below are from the L (local) end.
In the app: open X_L.cfg + X_L.dat, Fault Analysis line length 100 km and the parameters above, then R tab -> open X_R.
Travelling Wave section: Mode Single-ended / Double-ended.

AG_10km, AG_30km, AG_50km, AG_70km, AG_90km : A-G, bolted, inception at the voltage peak
AG_40km_Rf20 : A-G, 40 km, fault resistance 20 ohm, inception 60 deg
BG_25km      : B-G, 25 km, inception -30 deg
CA_60km      : C-A, 60 km, inception 0 deg
BC_30km      : B-C, 30 km, inception 0 deg
BCG_50km     : B-C-G, 50 km, inception 0 deg
ABC_80km     : three-phase, 80 km, inception at the voltage peak

Model (a test generator, not an EMT simulation): a 50 Hz phasor fault model seen from each end, plus travelling waves:
the fault launches a voltage step equal to minus the faulted-phase voltage at inception, split into Clarke modes; each mode
runs a Bewley lattice with reflections at both buses (bus surge impedance 60 ohm) and at the fault, with some damping.
Generator: gentw2.py (python3 gentw2.py <out folder> [case names]).
