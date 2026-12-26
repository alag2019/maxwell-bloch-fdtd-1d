# Maxwell-Bloch laser simulator (1D FDTD)

Simulate a pumped slab from its first photons to steady laser emission.

![Output of the example](example.png)

## Background

A laser is light coupled to excited atoms. FDTD advances the light; at every point a two-level equation gives the polarisation and the inversion. Threshold, gain saturation and spatial hole burning then follow without being put in by hand.

## Requirements

- Tested with MATLAB R2024b (24.2) on Windows 11. No toolbox is needed.
- Everything else is in this repository.

## How to run

1. Download this repository and open it as the current folder in MATLAB.
2. Type:

```matlab
test_tool      % checks the installation, prints PASS
run_example    % runs the example and draws the figure
```

`laser_slab.m` holds example parameters. The example starts a slab of index 3.5 at twice its threshold inversion.

## Files

| File | Content |
|---|---|
| `example.png` | figure made by the example |
| `gain_coefficient.m` | Line-centre intensity gain (1/m) of a two-level medium. |
| `laser_slab.m` | Example parameters: slab resonator of order 9 at 1.5 um. |
| `mb_fdtd.m` | 1D FDTD of Maxwell's equations coupled to a two-level medium. |
| `run_example.m` | example |
| `test_tool.m` | automatic checks |

## Functions: inputs and outputs

```text
g = gain_coefficient(N,d,T2,lam0,n)
  GAIN_COEFFICIENT  Line-centre intensity gain (1/m) of a two-level medium.

p = laser_slab()
  LASER_SLAB  Example parameters: slab resonator of order 9 at 1.5 um.

o = mb_fdtd(p)
  MB_FDTD  1D FDTD of Maxwell's equations coupled to a two-level medium.
     Medium (between x1 and x2), carrier-resolved, no rotating-wave approximation:
       P'' + (2/T2) P' + w0^2 P = -(2 w0 d^2/hbar) N E ,  N = N_upper - N_lower
       N'  = -(N - N0)/T1 + 2/(hbar w0) E P'
     p.dx grid step (m), p.nx cells, p.i1 p.i2 first/last cell of the medium,
     p.nbg index outside, p.nslab host index of the medium, p.lam0 (m), p.d dipole
     (C m), p.T1, p.T2 (s), p.N0 pumped inversion density (1/m^3, > 0 is gain),
     p.t total time (s), p.isrc, p.idet source and detector cells, p.E0 pulse
     amplitude (V/m), p.tw pulse width (s).
     o: t, Edet field at detector, N inversion profile at the end, Nmid(t) at the centre, Nav(t) mean, x
```

## Checks

Weak-pulse transmission through absorbing and amplifying slabs equals the analytic Lorentz medium; growth starts at the Fabry-Perot threshold.

## Limits

One dimension, two levels, no noise term: a weak pulse starts the laser. Keep about 20 or more cells per wavelength in the material.

## Origin

- Author: G. Alagappan
- Original codes: 2012-02-09 to 2012-10-15
- Rewritten, documented and tested as a stand-alone tool in December 2026.

## Authors and dates

Author: G. Alagappan. Original codes 2012-02-09 to 2012-10-15; rewritten or packaged in December 2026.

## Please cite

If you use this code in your work, please cite:

- G. Alagappan, "Slow Scale Maxwell – Bloch Equations for Active Photonic Crystals", Progress in Electromagnetics Research B 55, 169 (2013). https://doi.org/10.2528/PIERB13081201

Related work on the same topic, not an exact match to this code:

- G. Alagappan, S. John, and E. P. Li, "Macroscopic Response in Active Nonlinear Photonic Crystals", Opt. Lett. 38, 3514 (2013). https://doi.org/10.1364/OL.38.003514

## Licence

No licence has been chosen yet. Please ask the author before you reuse or redistribute this code.
