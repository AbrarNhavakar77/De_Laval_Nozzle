#!/usr/bin/env python3
"""
Quasi-1D isentropic nozzle theory (perfect gas) with an optional normal shock.

    A/A* = 1/M [ 2/(g+1) (1 + (g-1)/2 M^2) ]^((g+1)/(2(g-1)))
    p/p0 = (1 + (g-1)/2 M^2)^(-g/(g-1))      T/T0 = (1 + (g-1)/2 M^2)^-1

Used by postProcess.py; run on its own to print the key numbers.
"""
import numpy as np
from scipy.optimize import brentq
import nozzle_geometry as geo

g = 1.4
def area_ratio(M): return 1 / M * (2 / (g + 1) * (1 + (g - 1) / 2 * M**2)) ** ((g + 1) / (2 * (g - 1)))
def p_p0(M): return (1 + (g - 1) / 2 * M**2) ** (-g / (g - 1))
def T_T0(M): return 1 / (1 + (g - 1) / 2 * M**2)
def mach(ar, supersonic):
    if ar <= 1 + 1e-12: return 1.0
    return brentq(lambda m: area_ratio(m) - ar, 1 + 1e-9, 50) if supersonic else brentq(lambda m: area_ratio(m) - ar, 1e-9, 1 - 1e-9)
def shock(M1):
    M2 = np.sqrt((1 + (g - 1) / 2 * M1**2) / (g * M1**2 - (g - 1) / 2))
    p02_p01 = ((g + 1) / 2 * M1**2 / (1 + (g - 1) / 2 * M1**2)) ** (g / (g - 1)) * (2 * g / (g + 1) * M1**2 - (g - 1) / (g + 1)) ** (-1 / (g - 1))
    return M2, p02_p01

AE = geo.area_ratio(geo.L)                              # exit / throat
M_design = mach(AE, True)
pb_design = p_p0(M_design)                              # perfectly expanded
pb_shock_exit = pb_design * (1 + 2 * g / (g + 1) * (M_design**2 - 1))   # normal shock at the exit
pb_subsonic = p_p0(mach(AE, False))                     # choked, subsonic everywhere downstream

def shock_position(pb):
    """x of the normal shock for back pressure pb/p0 (between pb_shock_exit and pb_subsonic)."""
    def resid(xs):
        M1 = mach(geo.area_ratio(xs), True); M2, r = shock(M1)
        Ae_A2star = AE * r                                  # A2* = A*/(p02/p01)  ->  Ae/A2* = (Ae/A*)(p02/p01)
        return r * p_p0(mach(Ae_A2star, False)) - pb
    return brentq(resid, geo.XT + 1e-6, geo.L - 1e-6)

def solution(x, pb):
    """M, p/p0, T/T0 along x for back pressure pb/p0 (p0 = inlet total pressure)."""
    x = np.atleast_1d(x); xs = None
    if pb_shock_exit < pb < pb_subsonic: xs = shock_position(pb)
    M, P, T = [], [], []
    for xi in x:
        ar = geo.area_ratio(xi)
        if xi <= geo.XT: m = mach(ar, False); pr = p_p0(m)
        elif xs is None or xi < xs: m = mach(ar, True); pr = p_p0(m)
        else:
            M1 = mach(geo.area_ratio(xs), True); _, r = shock(M1)
            m = mach(ar * r, False); pr = r * p_p0(m)
        M.append(m); P.append(pr); T.append(T_T0(m))
    return np.array(M), np.array(P), np.array(T), xs

if __name__ == "__main__":
    print(f"Ae/A* = {AE:.4f}, design exit Mach = {M_design:.4f}")
    print(f"back pressure pb/p0: perfectly expanded {pb_design:.5f}, normal shock at exit {pb_shock_exit:.5f}, "
          f"choked-subsonic limit {pb_subsonic:.5f}")
    for pb in (0.75,):
        xs = shock_position(pb); M1 = mach(geo.area_ratio(xs), True)
        print(f"pb/p0 = {pb}: normal shock at x = {xs:.4f} m (A/A* = {geo.area_ratio(xs):.4f}, M1 = {M1:.4f}, M2 = {shock(M1)[0]:.4f})")
