# CrCl3 Four-State J/D Result

Convention:

```text
H = -J e_i.e_j - D (e_z)^2
J > 0: FM
D > 0: z easy-axis
```

Extracted from completed minimal five-configuration CrCl3 four-state calculations.

Result:

```text
J_CrCr = +5.708500 meV = 9.146e-22 J
D_Cr   = +0.008000 meV = 1.282e-24 J
```

Interpretation:

```text
CrCl3 nearest-neighbor exchange is ferromagnetic under this convention.
The single-ion anisotropy is extremely weak (+0.008 meV), near the numerical
precision of the four-state method. The system is effectively isotropic.
```

Extraction command:

```bash
python ../scripts/extract_scalar_jd.py CrCl3
```
