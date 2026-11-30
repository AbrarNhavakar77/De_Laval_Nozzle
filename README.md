# Converging–diverging (de Laval) nozzle: shockFluid vs quasi-1D gas dynamics

A 2D inviscid simulation of a planar de Laval nozzle in OpenFOAM-12 (blueCFD-Core 2024), checked
against quasi-one-dimensional isentropic flow with a normal shock. Same mesh, two back pressures:

| case | p<sub>b</sub>/p<sub>0</sub> | what should happen |
|---|---|---|
| `case_design` | 0.09393 | choked throat, shock-free expansion to M = 2.197 at the exit |
| `case_shock` | 0.75 | choked throat, normal shock at x = 0.418 m, subsonic diffusion to the exit |

<img width="1246" height="783" alt="mach_contours" src="https://github.com/user-attachments/assets/bebc05e1-b574-4028-b49f-d60401846054" />


In short: averaged over the cross-section, the CFD Mach number stays within 0.006 of theory on
average in both cases. The design case gives an exit Mach number of 2.194 against 2.197, and the
shock case puts the shock at 0.4176 m against 0.418 m. The mass flow is 0.2 % below the choked value.

<img width="1260" height="1400" alt="theory_back_pressure_sweep" src="https://github.com/user-attachments/assets/2a516427-e272-46c1-9c56-3340c55793e7" />


## 1. Theory

### Isentropic quasi-1D flow
For steady, adiabatic, inviscid flow of a calorically perfect gas through a slowly varying duct, mass,
momentum and energy conservation reduce to the area–velocity relation

$$\frac{dA}{A} = (M^2-1)\,\frac{du}{u}.$$

That one line explains the nozzle. A subsonic flow speeds up when the area shrinks, a supersonic flow
speeds up when it grows, and M = 1 can only occur where dA = 0, at the throat. Integrating with
constant stagnation conditions gives the area–Mach relation and the isentropic ratios:

$$\frac{A}{A^*} = \frac{1}{M}\left[\frac{2}{\gamma+1}\left(1+\frac{\gamma-1}{2}M^2\right)\right]^{\frac{\gamma+1}{2(\gamma-1)}},\qquad
\frac{p}{p_0} = \left(1+\frac{\gamma-1}{2}M^2\right)^{-\frac{\gamma}{\gamma-1}},\qquad
\frac{T}{T_0} = \left(1+\frac{\gamma-1}{2}M^2\right)^{-1}$$

Every A/A\* has two solutions, one subsonic and one supersonic. Which branch the flow takes downstream
of the throat depends on the back pressure.

### Choking
Once the throat is sonic, the mass flow depends only on the reservoir and the throat area:

$$\dot m = \frac{A^* p_0}{\sqrt{T_0}}\sqrt{\frac{\gamma}{R}}\left(\frac{2}{\gamma+1}\right)^{\frac{\gamma+1}{2(\gamma-1)}}$$

For the modelled half nozzle (h\* = 0.05 m, depth 0.01 m, p<sub>0</sub> = 1 bar, T<sub>0</sub> = 300 K) this
gives 0.11667 kg/s. Lowering p<sub>b</sub> further does not change it, because the information can no
longer travel upstream through the sonic throat.

### Normal shock in the diverging section
The shock is a discontinuity. Across it the stagnation temperature is conserved and the stagnation
pressure falls:

$$M_2^2 = \frac{1+\frac{\gamma-1}{2}M_1^2}{\gamma M_1^2-\frac{\gamma-1}{2}},\qquad
\frac{p_{02}}{p_{01}} = \left[\frac{\frac{\gamma+1}{2}M_1^2}{1+\frac{\gamma-1}{2}M_1^2}\right]^{\frac{\gamma}{\gamma-1}}
\left[\frac{2\gamma}{\gamma+1}M_1^2-\frac{\gamma-1}{\gamma+1}\right]^{-\frac{1}{\gamma-1}}$$

Because $\dot m \propto p_0 A^*$ is the same on both sides, the sonic reference area after the shock
grows: $A_2^* = A_1^*\,p_{01}/p_{02}$. Downstream, the flow follows the subsonic branch of the area
relation, based on $A/A_2^*$. The shock position is the root of

$$\frac{p_{02}}{p_{01}}\;\frac{p}{p_0}\!\left(M_{sub}\!\left[\frac{A_e}{A^*}\frac{p_{02}}{p_{01}}\right]\right) - \frac{p_b}{p_0} = 0,$$

which `tools/theory.py` solves with Brent's method.

For A<sub>e</sub>/A\* = 2 the regimes are:

| p<sub>b</sub>/p<sub>0</sub> | flow in the nozzle |
|---|---|
| > 0.9372 | subsonic everywhere, not choked |
| 0.5134 – 0.9372 | normal shock inside the diverging part, moving downstream as p<sub>b</sub> drops |
| 0.0939 – 0.5134 | shock-free inside, over-expanded jet (oblique shocks outside) |
| 0.0939 | design point, exit pressure matched |
| < 0.0939 | under-expanded, Prandtl–Meyer expansion outside |

A quick sanity check on the shock relations: put the shock exactly at the exit plane. The static
pressure behind it must then be p<sub>1</sub> times the normal-shock pressure ratio, 0.0939 × 5.465 =
0.513, which is the second limit in the table. For p<sub>b</sub>/p<sub>0</sub> = 0.75 the shock sits at
x = 0.418 m, with M<sub>1</sub> = 1.764 ahead of it and M<sub>2</sub> = 0.625 behind it.

### What quasi-1D theory leaves out
The real flow here is 2D. The walls turn the flow by up to about 9°, so the sonic line at the throat is
curved, and compression and expansion waves reflect between the wall and the symmetry plane. Quasi-1D
theory describes the cross-sectional average of that flow, so that is what I compare: the mass-weighted
Mach number and area-averaged pressure over each column of cells. The centreline is shown too. A normal shock in a 2D nozzle is also not quite normal: it bends near the wall. In a real nozzle
it interacts with the boundary layer and usually becomes a lambda shock with separation. The model
here is inviscid, so the comparison is with the ideal case only.

## 2. Geometry, mesh and solver

| | |
|---|---|
| geometry | planar, symmetric. Only the upper half is modelled, with a symmetry plane on the axis. Cosine wall contour with zero slope at inlet, throat and exit (`tools/nozzle_geometry.py`) |
| size | inlet and exit half-height 0.10 m, throat half-height 0.05 m at x = 0.2 m, length 0.7 m |
| mesh | blockMesh, two blocks, 420 × 50 cells, spline walls. Non-orthogonality 21°, skewness 0.30 |
| solver | `foamRun -solver shockFluid`: density-based, Kurganov–Tadmor central-upwind fluxes, van Leer limited reconstruction |
| gas | air, γ = 1.4, R = 287 J/kg K, inviscid (μ = 0) |
| inlet | total pressure 1 bar, total temperature 300 K. The inlet Mach number is set by the nozzle, not imposed |
| outlet | `waveTransmissive` pressure, relaxing to p<sub>b</sub> |
| walls / axis | slip / symmetry plane |
| time | 0.02 s (about 10 flow-through times) at Courant number 0.2, on 4 cores |

I used a density-based solver because the case is about shocks. A central-upwind scheme captures the
jump in two or three cells without any pressure–velocity coupling to tune.

Two choices decided whether this case worked at all.

The first is the start-up. The case starts like a shock tube: `setFields` fills the nozzle up to the
throat with reservoir gas and the rest with gas at the back pressure, then the "diaphragm" is
removed at t = 0. The flow chokes on its own, and the starting shock runs out through the exit.

The second is the outlet boundary condition. For inviscid flow, you may impose as many conditions as
there are characteristics entering the domain. A supersonic exit has none, so fixing the pressure
there over-specifies the problem. The solver meets the fixed value in the last few cells with a
non-physical jump. A plain zero-gradient pressure is correct once the exit is supersonic, but it
gives the flow nothing to start against. The non-reflecting `waveTransmissive` condition handles
both. It lets waves leave the domain, and it only relaxes the pressure slowly towards p<sub>b</sub>.
At a subsonic exit (the shock case) that sets the back pressure. At a supersonic exit it simply
matches what arrives.

## 3. Running it

In the blueCFD terminal:

```bash
cd case_design && ./Allrun && cd ..
cd case_shock  && ./Allrun && cd ..
python3 tools/postProcess.py          # plots and summary in results/
```

`Allrun` runs blockMesh, checkMesh, setFields, decomposePar, foamRun on 4 cores and reconstructPar.

| file | purpose |
|---|---|
| `tools/nozzle_geometry.py` | wall contour h(x), the one place to change the geometry |
| `tools/gen_cases.py` | writes both case folders (only needed after changing geometry, mesh or back pressures) |
| `tools/theory.py` | quasi-1D solution, shock position, critical pressure ratios |
| `tools/postProcess.py` | CFD vs theory: profiles, Mach contours, convergence, `results/summary.md` |
| `tools/plot_theory.py` | back-pressure sweep, theory only |

The scripts need python3 with numpy, scipy and matplotlib. They can run on a different machine from
OpenFOAM, as long as the case folders are copied across.

## 4. Results

### Design case, p<sub>b</sub>/p<sub>0</sub> = 0.0939

<img width="1260" height="980" alt="profiles_design" src="https://github.com/user-attachments/assets/55e7073f-a37f-413f-9a8d-403f9ab156c4" />


| | CFD | theory |
|---|---|---|
| exit Mach, mass-averaged | 2.194 | 2.197 |
| exit p/p<sub>0</sub>, area-averaged | 0.0939 | 0.0939 |
| Mach error along the nozzle, mean / max | 0.005 / 0.021 | |
| mass flow in / out | 0.11644 / 0.11645 kg/s | 0.11667 kg/s |

The flow was steady from about 5 ms. Inlet and outlet mass flow agree to the fifth digit, and both
are 0.2 % below the choked value. That small deficit is what I'd expect in 2D. The sonic line at the
throat is curved, so the effective throat is a little smaller than the geometric one. This is the
same effect that gives real nozzles a discharge coefficient just below 1.

The centreline reaches Mach 2.29 at the exit, against 2.04 at the wall. Expansion waves from the
diverging wall focus on the axis, so the centre over-expands. The cross-section average still comes
out at 2.194. That is the main reason to compare averages with quasi-1D theory, not the centreline.

### Shock case, p<sub>b</sub>/p<sub>0</sub> = 0.75

<img width="1260" height="980" alt="profiles_shock" src="https://github.com/user-attachments/assets/44a517f4-20d7-49f9-b403-3311c8fad661" />


| | CFD | theory |
|---|---|---|
| shock position, cross-section average | 0.4176 m | 0.4180 m |
| shock position, centreline | 0.4194 m | |
| exit Mach, mass-averaged | 0.385 | 0.380 |
| exit p/p<sub>0</sub>, area-averaged | 0.746 | 0.750 |
| Mach error away from the shock, mean / max | 0.006 / 0.021 | |

The shock is captured in two to three cells, and the jump matches the normal-shock relations.
The shock is slightly curved: it sits further downstream on the axis than near the wall, which is
visible in the contour plot. That curvature is real 2D behaviour, not error.

<img width="1680" height="560" alt="convergence" src="https://github.com/user-attachments/assets/db760b7c-1d4e-45e1-9a81-006fe092ff07" />


This run was not quite steady at 0.02 s. The centreline shock position was still creeping
downstream (0.4124, 0.4152 and 0.4194 m at 16, 18 and 20 ms), and the outlet mass flow was still
about 1 % above the inlet. The pressure behind a shock in a diverging duct only settles once the
subsonic region downstream has adjusted to p<sub>b</sub>, and that takes several acoustic transits. The
next step is to extend this case to 0.04 s and confirm where the shock stops.

## References
- J. D. Anderson, *Modern Compressible Flow*, 3rd ed., ch. 3 and 5
- A. Kurganov, E. Tadmor, *J. Comput. Phys.* 160 (2000) 241–282
- C. J. Greenshields et al., "Implementation of semi-discrete, non-staggered central schemes in a
  colocated, polyhedral, finite volume framework, for high-speed viscous flows", *Int. J. Numer. Meth.
  Fluids* 63 (2010) 1–21

