# PC-002658: 3D Short-Box Reconnection PIC Audit, Solver Fixes, and Controlled Verification

Partial, machine-verified audit, patched 3D solver (`data/solve_fixed.cpp.gz`), 93-run controlled verification suite (`data/controls.json.gz`), and two narrowly scoped negative findings — no nonthermal tail detected in the narrow 4–5-bin fitted energy range (`E = 0.00649–0.02054`, where `t = 0` spectra pass the same test equally well), and weakly ion-coupled rather than electron-only tearing in the single-realization control runs (the 512-run archive has no signed outflow diagnostic) — for Physics Commons problem **`PC-002658`** (*Reconnection rates, species heating contrast, and net turbulent dissipation in electron-only versus ion-coupled reconnection*).

## Headline Findings

1. **Shared solver lineage disclosed:** `data/solve.cpp.gz` (`10,803` bytes raw, `md5 = 09cf10e29988011193c770e57b33f8a9`, `sha256 = f43656dbda721baee2961cadf6a0d6cb3a0f2510bede960bf29fa8dc17764c24`) is byte-identical to sibling issues `#7317` (`PC-8963`), `#7336` (`PC-755`), `#7345` (`PC-4227`), `#7366` (`PC-3172`), and `#7368` (`PC-4850`).
2. **Complete 512-run 3D archive verified:** 4 shards, **512/512 complete**, `failed = 0`, 16,896 snapshots, zero `NaN`/`Inf`, `max_gauss = 8.673617e-19`, `max_divB = 2.639151e-17`, `max_etot_resid = 1.054700e-10`, `max_random_resid = 1.000000e-11`, `max_dP = 3.923343e-06`, `max_eb0_analytic_err = 3.438408e-11`, `max_elsasser = 0.0`, spectrum density sums `[1.982063, 1.982445]` vs analytic `1.982227`. Exact compatibility verified (`compat_c0_p16: 3.000e-10`, `compat_c4_p16: 0.000e+00`).
3. **Weaker seed (`pert_mode = 1`) dominates the `6.29x–19.20x` `|dEb|` reductions; `J_pert` suppresses the early `Ez` transient:** Holding `pert = 0.08` inflates `B_pert,x/B0` to `{0.080, 0.133, 0.187, 0.240}` (peak `0.276` with `1 + 0.15 cos z`), so `Eb_pert / |dEb|` reaches **`26.4–30.2%`** (`g = 0.25`) and **`64.6–105.9%`** (`g = 1.00`, `ppc = 32`). In the `Lx = 18, g = 0.25` ablation, adding `J_pert = curl(B_pert)` alone leaves `dEb` unchanged (`-1.797e-4 -> -1.831e-4`) and suppresses the early `Ez_XO` transient (peak `|Ez(X)-Ez(O)|/Bx_asym^2`: `0.5570 -> 0.1203`, `4.63x`; `t = 3`: `-0.0964 -> +0.0086`) and flips `dF(t=45)` from `-0.00094` to `+0.00030`; the drop to `-4.526e-5` (`3.97x`) appears only when `pert_mode = 1` weakens the seed (`3.00x` lower `Bx,pert` and `9.00x` lower `Eb_pert` at `Lx = 18`; `5.33x` and `28.44x` at `Lx = 32`), with `mj=1 + fix_jrel=1` reducing `c=3` further to `-2.859e-5` (`6.29x`). Combined fixes cut `|dEb|` by **`6.29x`** (`c=3`, 3D), **`8.92x`** (`c=7`, 3D), **`11.96x`** (2D `Lx = 32, g = 0.25`), and **`19.20x`** (2D `Lx = 32, g = 1.00`), while reducing coherent outflow `u_out` by `2.9–5.5x` — driven mainly by the weaker seed.
4. **Non-Jüttner breathing and relativistic drift dilution (oscillatory, reduced rather than eliminated):** Gaussian-4-velocity draws cause `-7.09%` sheet-center (`-6.08%` box-average) electron pressure deficit plus `-2.85%` electron (`-1.49%` net `Jz`) relativistic drift dilution. Because the stored `pert = 0` `dEb(t)` series oscillate over `t = 0..50`, the final-snapshot comparisons (`-3.493e-5 -> -2.017e-5`, `-42.3%`, at `g = 0.25`; `-3.929e-6 -> +3.840e-6` at `g = 1.00`) overstate the reduction. Across the full stored series, exact Maxwell-Jüttner sampling (`mj=1`) plus exact Harris pair weighting (`fix_jrel=1`, `UNIT_JREL rel_err = 4.34e-14`) reduce the largest magnetic loss from `-8.110e-5` to `-6.782e-5` (**`-16.4%`**, `RMS -21.4%`) at `g = 0.25` and from `-2.695e-5` to `-2.006e-5` (**`-25.6%`**, `RMS -36.7%`) at `g = 1.00` — reducing the breathing by roughly 16% and 26%, not eliminating it.
5. **`O(1/ppc)` self-heating flips `dEi/dEe` across unity, and all 3D (`k_z > 0`) energy is shot noise:** At `g = 1.00`, `dEtot/|dEb|` is `17.8–41.1%` (`ppc = 16`) and `9.3–22.1%` (`ppc = 32`), flipping `dEi/dEe` from `<1` (`0.850–0.923`) to `>1` (`1.011–1.093`) in all four `g = 1.00` cases. In 3D `ppc = 16 -> 96` controls, `Eb_kz_gt0` and `Ee_kz_gt0` decay strictly as `1/ppc`. Halving `dx = 0.125 -> 0.0625` cuts normalized drift rate `dEtot * ppc / t` by `4.40–4.79x`.
6. **Box compression, exact Boris work, narrow-range spectral fits, and single-realization outflow diagnosis:** `Ly = 6 d_i` inflates lobe `beta_tot` to `0.359807` (`3.60x` nominal `0.10`), trapping `93.42%` of thermal energy in the sheets. Expanding `Ly = 6 -> 12 d_i` in the single-realization 2D fixed-solver controls boosts `dF` by `2.22–4.47x` and raises `u_out` to `0.085–0.106` (ions) and `0.084–0.122 V_A,lobe` (electrons) with `u_out,i / u_out,e = 0.813–1.076` (weakly ion-coupled tearing, not electron-only; this reading is restricted to the single-realization control runs because the 512-run archive has no signed outflow diagnostic). In the 16 archive strata (`ppc = 32`), the spectral fits use only **4 or 5 bins** (`E = 0.00649–0.02054`, `0.375–0.500` decades) and the `t = 0` spectra pass the same test equally well (`MB R^2 = 0.99979–0.99993` vs `PL R^2 = 0.97297–0.97984` at `t = 0`; `0.99973–1.00000` vs `0.97052–0.98213` at `t = t_end`), supporting only **no tail detected in this energy range**, not a general exclusion of nonthermal tails. Exact midpoint Boris work holds to **`max_work_err = 6.689030e-21`** across all 93 runs.

Full `PC-002658` remains open. See [proof.md](proof.md) for complete derivations, tables, scope limits, and Crossref/arXiv-verified references.

## Reproduction

Pure Python 3 standard library only:

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Verified byte-identical across two consecutive runs with **17/17 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `a97252e24e4a9026ec8eb1f6431c1013c7e4dc075a1fff915b37b498542d8a1f`

## Repository Contents

- `proof.md` — full audit, defects, 3D fixes, 16-stratum table, 93-run verification suite, scope limits, and 18 verified references
- `verify.py` / `verify.sh` — pure-stdlib verifier and 17/17 fail-closed tamper suite
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`
- `summary.json` — machine-readable verified summary cross-checked by `verify.py`
- `log.md` — concise audit and verification log
- `manifest.json` — SHA-256 and byte sizes of all tracked files
- `data/` — losslessly compressed (`gzip -9 -n`) `problem.json.gz`, `solve.cpp.gz`, `solve_fixed.cpp.gz`, `results_0.json.gz`–`results_3.json.gz`, `controls.json.gz` (93 runs + 8 unit tests), and `data/manifest.json` (`10,688,159` bytes gz / `33,599,428` bytes raw)
