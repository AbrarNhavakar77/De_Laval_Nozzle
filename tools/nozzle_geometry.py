"""Planar 2D converging-diverging nozzle (half, symmetric about y = 0).
Smooth cosine contours with zero slope at inlet, throat and exit.
Quasi-1D theory: A/A* = h/h_t (unit depth). Edit the numbers here;
gen_case.py and theory.py both read them."""
import numpy as np
HT = 0.05        # throat half-height [m]
AR_IN = 2.0      # inlet area / throat area   (M_in = 0.306)
AR_EX = 2.0      # exit area / throat area    (design exit Mach 2.197)
XT = 0.20        # throat position = converging length [m]
L = 0.70         # total length [m] (diverging length L - XT; max wall angle ~9 deg)
HI, HE = HT * AR_IN, HT * AR_EX

def height(x):
    x = np.asarray(x, float)
    conv = HT + (HI - HT) * 0.5 * (1 + np.cos(np.pi * np.clip(x / XT, 0, 1)))
    div = HT + (HE - HT) * 0.5 * (1 - np.cos(np.pi * np.clip((x - XT) / (L - XT), 0, 1)))
    return np.where(x <= XT, conv, div)

def area_ratio(x): return height(x) / HT
