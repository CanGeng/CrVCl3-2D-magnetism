# VCl3 2x2 Zigzag ISIF=2 Relax Result

Source job: `207520.mgt01` (`vcl3-relax-05_zigzag`)

Input structure: same as `../05_zigzag/POSCAR` (FM-relaxed geometry with zigzag magnetic moments).

## Status

The run completed normally:

```text
reached required accuracy - stopping structural energy minimisation
END=Sun Jul  5 11:34:27 CST 2026 status=0
```

## Final Energetics

From `OUTCAR` / `OSZICAR`:

```text
Ionic step 1: F = -77.25866665 eV
Ionic step 2: F = -77.25887976 eV
Ionic step 3: F = -77.25901221 eV
```

Final energy:

```text
F = -77.25901221 eV
```

Relative to the same-geometry zigzag static energy `-77.25866563 eV`, the ISIF=2 relaxation lowers the energy by:

```text
Delta E = -0.00034658 eV/cell = -0.3466 meV/cell = -0.0433 meV/V
```

This relaxation correction is much smaller than the earlier FM-zigzag same-geometry gap of `22.544 meV/cell`.

## Forces And Cell

Final maximum force magnitude:

```text
max |F_i| = 0.005962 eV/Ang
```

The lattice is unchanged, as expected for `ISIF = 2`:

```text
initial lengths = 12.166109 12.166109 29.494786 Ang
final lengths   = 12.166109 12.166109 29.494786 Ang
initial angles  = 90.000000 90.000000 120.000000 deg
final angles    = 90.000000 90.000000 120.000000 deg
```

## Local Magnetic Moments

Final V-site local moments from the last `magnetization (x)` block:

```text
V sites 1-8: -1.922 -1.922 -1.922 -1.922 +1.922 +1.922 +1.922 +1.922 mu_B
```

The intended zigzag spin pattern is preserved.

## Interpretation

The zigzag ISIF=2 relaxation converged cleanly and preserves the zigzag magnetic state. The relaxation energy gain is only about `0.35 meV/cell`, so it does not challenge the earlier same-geometry conclusion that FM remains lower than zigzag for VCl3.
