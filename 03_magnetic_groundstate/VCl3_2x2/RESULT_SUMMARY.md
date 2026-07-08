# VCl3 2x2 Same-Geometry Magnetic Static Results

Source geometry: FM-relaxed VCl3 2x2 supercell.

Atom count: 32 atoms (8 V + 24 Cl).

Reference: `01_FM`.

Decision: `02_Neel_AFM` and `03_stripy` were stopped early because their energies were already clearly much higher than FM/zigzag, so continuing would waste compute resources.

| cfg | status | E (eV/cell) | E (eV/atom) | Delta vs FM (meV/cell) | Delta vs FM (meV/atom) | Delta vs FM (meV/V) | V local moments (mu_B) |
|---|---:|---:|---:|---:|---:|---:|---|
| `01_FM` | complete | -77.28120981 | -2.41503781 | 0.000 | 0.000 | 0.000 | +1.931 +1.931 +1.931 +1.931 +1.931 +1.931 +1.931 +1.931 |
| `02_Neel_AFM` | stopped/incomplete | -77.17555437 | -2.41173607 | 105.655 | 3.302 | 13.207 | not final / unavailable |
| `03_stripy` | stopped/incomplete | -77.16744440 | -2.41148264 | 113.765 | 3.555 | 14.221 | not final / unavailable |
| `04_stripy` | complete | -77.22581170 | -2.41330662 | 55.398 | 1.731 | 6.925 | -1.915 -1.915 +1.915 +1.915 +1.915 +1.915 -1.915 -1.915 |
| `05_zigzag` | complete | -77.25866563 | -2.41433330 | 22.544 | 0.705 | 2.818 | -1.922 -1.922 -1.922 -1.922 +1.922 +1.922 +1.922 +1.922 |


Stopped-case final SCF trend:

| cfg | final DAV steps | E (eV) | dE (eV) | rms(c) |
|---|---:|---:|---:|---:|
| `02_Neel_AFM` | 53 | -77.17591955 | -1.280e-04 | 7.420e-02 |
| `02_Neel_AFM` | 54 | -77.17594551 | -2.596e-05 | 7.410e-02 |
| `02_Neel_AFM` | 55 | -77.17594822 | -2.708e-06 | 7.420e-02 |
| `02_Neel_AFM` | 56 | -77.17588779 | 6.043e-05 | 7.450e-02 |
| `02_Neel_AFM` | 57 | -77.17555437 | 3.334e-04 | 7.600e-02 |
| `03_stripy` | 52 | -77.16737864 | -5.838e-04 | 3.660e-02 |
| `03_stripy` | 53 | -77.16705071 | 3.279e-04 | 3.640e-02 |
| `03_stripy` | 54 | -77.16715576 | -1.051e-04 | 3.630e-02 |
| `03_stripy` | 55 | -77.16620375 | 9.520e-04 | 3.640e-02 |
| `03_stripy` | 56 | -77.16744440 | -1.241e-03 | 3.910e-02 |

Interpretation: the stopped cases still had higher residuals than fully converged runs, but their last-step energy changes were already small compared with their large energy separation from FM/zigzag. Therefore stopping them is sufficient for screening and resource saving.

Notes:
- Energies for stopped/incomplete calculations are last available SCF energies and are used only for screening, not final publication values.
- Completed FM, stripy04, and zigzag local moments match their intended magnetic states.
- `05_zigzag` was selected for ISIF=2 follow-up relaxation; FM is not rerelaxed because the common geometry is already FM-relaxed.
- `02_Neel_AFM` and `03_stripy` were stopped early due to large energy separation from FM/zigzag.
