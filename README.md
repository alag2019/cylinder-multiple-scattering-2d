# Multiple scattering of light by many parallel cylinders

Compute the field and the cross sections when a plane wave meets a finite group of parallel rods in any arrangement.

![Output of the example](example.png)

## Background

Finite photonic crystals, line defects and random rod arrays have no periodicity to exploit. Here every rod scatters into cylindrical (Hankel) waves, and Graf's addition theorem expresses each wave as light arriving at all other rods. One linear system couples them exactly.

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

The example sends light into 100 rods with a missing row and shows it being guided along the gap.

## Files

| File | Content |
|---|---|
| `example.png` | figure made by the example |
| `field_map.m` | Total electric field (unit incident amplitude) at the points X, Y. |
| `run_example.m` | example |
| `scatter_cylinders.m` | 2D multiple scattering of a plane wave by parallel cylinders. |
| `test_tool.m` | automatic checks |

## Functions: inputs and outputs

```text
E = field_map(s,X,Y)
  FIELD_MAP  Total electric field (unit incident amplitude) at the points X, Y.

s = scatter_cylinders(pos,r,ne,ni,lambda,theta,mmax)
  SCATTER_CYLINDERS  2D multiple scattering of a plane wave by parallel cylinders.
     pos    N x 2 centre coordinates; r cylinder radius; ne, ni outside/inside index
     lambda vacuum wavelength; theta propagation direction of the wave (rad)
     mmax   highest angular order kept (default 3)
     E is parallel to the cylinder axis; time convention exp(-i*w*t).
     s holds the solution (scattered b, exciting a) and the cross sections per unit
     length: s.Cext (optical theorem) and s.Csca (far-field integral).
```

## Checks

Optical theorem (extinction = scattering for lossless rods, 1e-6); extra extinction with absorbing rods; continuity of field and derivative at a rod surface.

## Limits

Electric field parallel to identical, non-overlapping rods. Memory grows with (number of rods x orders) squared. This version uses outgoing Hankel waves and the index factors at the rod surface; the 2010 scripts did not.

## Origin

- Author: G. Alagappan
- Original codes: 2010-07-12 to 2010-07-16
- Rewritten, documented and tested as a stand-alone tool in December 2026.

## Authors and dates

Author: G. Alagappan. Original codes 2010-07-12 to 2010-07-16; rewritten or packaged in December 2026.

## Please cite

No paper was found that describes exactly this code. If you use it, please cite this repository and, where it fits, the related work:

- Q. G. Du and G. Alagappan, "Geometrically Distributed Aperiodic Circular Photonic Crystals with Broad and Isotropic Photonic Band Gaps", Opt. Comm. 284, 2239 (2011). https://doi.org/10.1016/j.optcom.2011.01.001

## Licence

No licence has been chosen yet. Please ask the author before you reuse or redistribute this code.
