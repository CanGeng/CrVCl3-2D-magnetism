# VCl3 Four-State J/D Result

Convention:

```text
H = -J e_i.e_j - D (e_z)^2
J > 0: FM
D > 0: z easy-axis
```

Extracted from completed minimal five-configuration VCl3 four-state calculations.

Result:

```text
J_VV = +3.642000 meV = 5.835e-22 J
D_V  = -0.686000 meV = -1.099e-22 J
```

Interpretation:

```text
VCl3 nearest-neighbor exchange is ferromagnetic under this convention.
The single-ion anisotropy is negative (D = -0.686 meV), corresponding to
an easy-plane anisotropy. This is consistent with the orbital degree of
freedom in V3+ (3d2) and the trigonal distortion of the octahedral environment.
```

Extraction command:

```bash
python ../scripts/extract_scalar_jd.py VCl3
```
