# CrI3 Four-State J/D Result

Convention:

```text
H = -J e_i.e_j - D (e_z)^2
J > 0: FM
D > 0: z easy-axis
```

Extracted from completed minimal five-configuration CrI3 four-state calculations:

```text
group_1/conf_1
group_1/conf_2
group_1/conf_3
group_2/conf_1
group_2/conf_2
```

Result:

```text
J_CrCr = +11.692250 meV = 1.873305e-21 J
D_Cr   =  +0.226000 meV = 3.620919e-23 J
```

Interpretation:

```text
CrI3 nearest-neighbor exchange is ferromagnetic under this convention.
The single-ion anisotropy is positive, corresponding to a z easy-axis.
```

Extraction command:

```bash
python ../scripts/extract_scalar_jd.py CrI3
```
