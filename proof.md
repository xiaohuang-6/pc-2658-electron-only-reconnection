# PC-002658: Deep Audit, 3D Solver Fixes, and Controlled Verification of Short-Box Spectral-Maxwell PIC Reconnection

## 1. Executive Summary and Scope

Physics Commons problem **`PC-002658`** (*Reconnection rates, species heating contrast, and net turbulent dissipation in electron-only versus ion-coupled reconnection*) asks, in a specified three-dimensional turbulent electron–ion plasma, for: (i) the classification of active current-sheet sites into electron-only versus ion-coupled reconnection, (ii) the distributions of normalized reconnection rates and species heating/energization efficiencies in each regime, (iii) the distinction among bulk, thermal, and nonthermal energy channels, and (iv) the regime-resolved shares of total turbulent cascade power $\varepsilon$ via $\varepsilon_{\mathrm{rec}} \approx \sum_j f_j \alpha_j V_{A,j}^3 R_j / \lambda_j$.

The archived 512-run 3D dataset (`data/results_0.json.gz`–`results_3.json.gz`) is **not** a sustained 3D turbulence simulation and contains no event classifier or cascade power $\varepsilon$. It is a controlled 3D double-current-sheet benchmark spanning box lengths $L_x \in \{6, 10, 14, 18\}\,d_i$ ($L_y = 6\,d_i$, $L_z = 1.5\,d_i$, $\Delta x = 0.125\,d_i = 0.625\,d_e$, $\Delta t = 0.04\,\omega_{pi}^{-1}$, $m_i/m_e = 25$, $B_0 = 0.12$, $\beta = 0.1$, $T_i/T_e = 1$, $\delta = 0.65\,d_i$, $n_s = 2$, seed amplitude `pert = 0.08`, guide fields $B_g/B_0 \in \{0.25, 1.00\}$) with 64 realizations per case alternating $\mathrm{ppc} \in \{16, 32\}$.

This submission provides a **partial, machine-verified audit, patched 3D solver (`data/solve_fixed.cpp.gz`), 93-run controlled verification suite (`data/controls.json.gz`), and two narrowly scoped negative findings**: (a) no nonthermal tail is detected in the narrow 4–5-bin fitted energy range (`E = 0.00649–0.02054`, where `t = 0` spectra pass the same test equally well, so nonthermal tails outside this range are not excluded), and (b) at peak electron outflow (one common snapshot), the single-realization fixed-solver control runs exhibit weakly ion-coupled rather than electron-only tearing (the 512-run archive has no signed outflow diagnostic; late-time outflows decay or reverse, and the `Ly = 6 -> 12` comparison is confounded by doubled seed `By` and initial flux under `pert_mode = 1`). **Full `PC-002658` remains open.**

### Shared Solver Lineage Disclosure

The unpatched reference solver `data/solve.cpp.gz` (`10,803` bytes raw, `md5 = 09cf10e29988011193c770e57b33f8a9`, `sha256 = f43656dbda721baee2961cadf6a0d6cb3a0f2510bede960bf29fa8dc17764c24`) is byte-identical to the multi-problem spectral-Maxwell PIC codebase shared with Physics Commons issues `#7317` (`PC-8963`, 3D `!wave` spanwise/perturbation scan), `#7336` (`PC-755`, balanced `wave=true` branch), `#7345` (`PC-4227`, imbalanced `wave=true` branch), `#7366` (`PC-3172`, 2D low-beta `!wave` branch), and `#7368` (`PC-4850`, 2D `!wave` guide-field/beta scan). Here `PC-2658` executes the 3D `!wave` branch (`nz = 12`) and extends the `!wave` fixes to full 3D ($\nabla \times \mathbf{B}_{\mathrm{pert}}$ with $J_x, J_y, J_z$, exact Maxwell-Jüttner sampling, exact relativistic Harris pair weighting `fix_jrel`, exact midpoint Boris work, $k_z$-split energies, $z$-averaged outflow Fourier projections, and Hall quadrupole diagnostics).

---

## 2. Archive Completeness and Machine-Verified Invariants

All 4 shards pass every strict schema, finiteness, conservation, and analytic initialization check:

| Invariant | Verified Value |
|---|---|
| Complete / total runs (`failed`) | `512 / 512` (`failed = 0`) |
| Total snapshots (`33` per run) | `16,896` (`non_finite = 0`) |
| `max |i k · E_k - rho_k|` (`gauss`) | `8.673617e-19` |
| `max |k · B_k|` (`divB`) | `2.639151e-17` |
| `max |Etot - (Eb + Ee + Eki + Eke)|` | `1.054700e-10` |
| `max |random - (kinetic - bulk)|` | `1.000000e-11` |
| `max |P(t) - P(0)|` | `3.923343e-06` |
| `max |Eb(0) - Eb_analytic|` | `3.438408e-11` |
| `max |Elsasser_±|` (`!wave` unused placeholder) | `0.0` |
| Spectrum density sum `[min, max]` (both species) | `[1.982063, 1.982445]` vs analytic `1.982227` |
| Exact compatibility `compat_c0_p16` (`c=0, rep=0`) | `max_err = 3.000e-10` (9-sig-fig JSON rounding) |
| Exact compatibility `compat_c4_p16` (`c=4, rep=0`) | `max_err = 0.000e+00` (exact match) |

Units set $c = \varepsilon_0 = \mu_0 = m_i = q_i = n_{\mathrm{up}} = 1$. With $L_y = 6\,d_i$, $k_y = 2\pi / 6 = 1.047198$, $L_z = 1.5\,d_i$, $k_{z1} = 2\pi / 1.5 = 4.188790$ ($f(k_{z1}) = \exp(-\frac{1}{2}\Delta x^2 k_{z1}^2) = 0.871902$), and $\delta = 0.65\,d_i$, the lobe midplane ($y = 0$) satisfies:

- $1/(k_y \delta) = 1.469123$, $\tanh(1/(k_y \delta)) = 0.899410$, $B_{x,\mathrm{asym}} = 0.107929$, $B_{x,\mathrm{asym}}^2 = 0.01164871$ (vs $B_0^2 = 0.0144$).
- $a_{\mathrm{lobe}} = \mathrm{sech}^2(1/(k_y \delta)) = 0.191062$, $n_{\mathrm{lobe}} = 1.382124$, $V_{A,\mathrm{lobe}} = B_{x,\mathrm{asym}}/\sqrt{n_{\mathrm{lobe}}} = 0.091805$.
- Nominal $T_{\mathrm{up}} = \beta B_0^2 / 4 = 3.60 \times 10^{-4}$ ($\lambda_{De,\mathrm{up}} = 0.01897$, $\Delta x / \lambda_{De,\mathrm{up}} = 6.59$), whereas lobe-midplane $T_{\mathrm{lobe}} = 7.58125 \times 10^{-4}$, inflating $\beta_{e,\mathrm{lobe}}(B_x) = 0.179904$ and $\beta_{\mathrm{tot,lobe}}(B_x) = 0.359807$ (**$3.60\times$ nominal $\beta = 0.10$**; $0.334002$ with $g=0.25$ and $0.160902$ with $g=1.00$).
- **`93.42%`** of initial thermal energy resides inside the Harris sheets ($|y - y_{\mathrm{sheet}}| \le 2\delta$), only **`6.58%`** in the upstream lobes.
- Initial single-pass Gaussian field filtering drops the unperturbed Harris magnetic energy by **`filter_dEb = -6.894174e-05`** ($0.0036639836 \to 0.0035950418$), unrecorded by the unfiltered Parseval diagnostic `Eb(0)` — comparable to the entire `dEb = -8.36e-5` in `c=0` and **$3.1\times$ larger** than `dEb = -2.20e-5` in `c=4`.

---

## 3. Code Audit: All Defects Found and Fixes Verified

Line references refer to archived `data/solve.cpp.gz`.

1. **Aspect-ratio blowup of seed perturbation (`pert*(ky/kx)`, line 63):**
   $B_{x,\mathrm{pert}} = B_0 p (k_y/k_x) \cos x \cos y \, e(z)$ and $B_{y,\mathrm{pert}} = B_0 p \sin x \sin y \, e(z)$ with $e(z) = 1 + 0.15\cos z$. Although $\nabla\cdot\mathbf{B}_{\mathrm{pert}} = 0$ identically even with $e(z)$ (since $\partial_z B_z = 0$), holding `pert = 0.08` fixed forces $p_{bx} = \{0.0800, 0.1333, 0.1867, 0.2400\}$ (peak $1.15\,p_{bx}$ up to **$0.2760\,B_0$** at $L_x = 18\,d_i$). Consequently $\Delta E_{B,\mathrm{pert}} = \frac{1}{8} B_0^2 (p_{bx}^2 + p_{by}^2)(1 + \frac{1}{2} 0.15^2)$ grows **`5.00x`** from `2.330e-5` ($L_x = 6$) to `1.165e-4` ($L_x = 18$), amounting to **`26.4–30.2%` of $|\Delta E_B|$** at $g = 0.25$ and **`64.6–105.9%` of $|\Delta E_B|$** at $g = 1.00$ ($\mathrm{ppc}=32$).
   - **Fix (`--pert_mode 1`):** Hold $p_{bx} = p$ constant and set $p_{by} = p(k_x/k_y)$, keeping $\nabla\cdot\mathbf{B}_{\mathrm{pert}} = 0$ with $L_x$-independent $B_{x,\mathrm{pert}}$ amplitude. This weakens the seed itself: at $L_x = 18\,d_i$, $p_{bx}$ drops **$3.00\times$** ($0.2400 \to 0.0800$) and $\Delta E_{B,\mathrm{pert}}$ drops **$9.00\times$** (`1.165e-4 -> 1.294e-5`); at $L_x = 32\,d_i$, $p_{bx}$ drops **$5.33\times$** ($0.4267 \to 0.0800$) and $\Delta E_{B,\mathrm{pert}}$ drops **$28.44\times$** (`3.392e-4 -> 1.193e-5`).

2. **Missing 3D perturbation current $\mathbf{J}_{\mathrm{pert}} = \nabla \times \mathbf{B}_{\mathrm{pert}}$ (lines 61–85):**
   $\mathbf{B}_{\mathrm{pert}}$ is initialized with zero balancing current, launching an immediate inductive $E_z$ transient at $t = 0$. In 3D with $e(z) = 1 + 0.15\cos(k_{z1} z)$, the exact divergence-free curl has all three components:
   $$J_x = +0.15 k_{z1} B_0 p_{by} \sin X \sin Y \sin Z,\quad J_y = -0.15 k_{z1} B_0 p_{bx} \cos X \cos Y \sin Z,\quad J_z = B_0 e(Z)(p_{by} k_x + p_{bx} k_y)\cos X \sin Y.$$
   At $L_x = 18$, $(J_x, J_y, J_z)$ amplitudes reach $(0.0060, 0.0181, 0.0335)$ (vs Harris peak $B_0/\delta = 0.1846$).
   - **Fix (`--fix_jpert 1`):** Applies exact 3D Lorentz boost for $-\mathbf{J}_{\mathrm{pert}}/n$ on electrons (verified by `UNIT_CURL3D`: `max_curl = 5.13e-12`, `max_divB = 3.82e-12`, `max_divJ = 5.07e-12`; `UNIT_BOOST roundtrip_err = 8.33e-17`). Its effect is limited to suppressing the early inductive $E_z$ transient — cutting peak $|E_z(X) - E_z(O)|/B_{x,\mathrm{asym}}^2$ by **`4.63x`** in `c=3` (`0.5570 -> 0.1203`; at $t = 3$, `-0.0964 -> +0.0086`) and **`5.19x`** in `c=0` (`0.3717 -> 0.0716`; at $t = 3.12$, `-0.3717 -> -0.0104`) — and flipping `c=3` $\Delta F(t=45)$ from `-0.00094` to `+0.00030`, while leaving $|\Delta E_B|$ and $u_{\mathrm{out}}$ essentially unchanged (`c=3`: `-1.797e-4 -> -1.831e-4`, $u_{\mathrm{out}} = (0.0110, 0.0140) \to (0.0112, 0.0133)$; `c=0`: `-8.413e-5 -> -8.390e-5`).

3. **Non-Jüttner Gaussian-4-velocity pressure deficit (lines 80–83):**
   Drawing $\mathbf{u} \sim \mathcal{N}(0, (T/m)I_3)$ rather than a Maxwell-Jüttner distribution creates a sheet-center electron pressure ratio $P_e/(nT) = 0.92908$ (`-7.09%`, vs ions `0.99672`) and box-averaged deficit $\Delta P_e/P_{\mathrm{ideal}} = -6.08\%$ ($-1.294 \times 10^{-4}$ vs ions $-0.28\%$). Note that the difference between initial kinetic energies $E_{i0} = 0.003621$ and $E_{e0} = 0.003107$ (`0.000514`) is mostly the $m_i/m_e = 25$ ion drift energy (`~0.000414`), with the remaining `~0.000100` (`-3.1%`) due to the relativistic Gaussian-$\mathbf{u}$ shortfall (`Ei0_gauss_ana = 0.003619`, `Ee0_gauss_ana = 0.003109`).
   - **Fix (`--mj 1`):** Exact 4-component Gamma-mixture rejection sampler for Maxwell-Jüttner $p(u) \propto u^2 e^{-(\gamma - 1)/\theta}$ using $\sqrt{K+2} \le \sqrt{2} + \sqrt{K}$ (`UNIT_MJ` at $\theta = 0.033$: $P/T = 1.0012$, $E/T = 1.5618$ vs exact asymptotic $1.5 + \frac{15}{8}\theta = 1.5619$).

4. **Relativistic Harris drift dilution (lines 81–84):**
   Boosting equal-weight opposite thermal draws by $v_d$ along $z$ yields $\langle v_z' \rangle / v_d = \langle (1 + u_\perp^2)/(1 + u_\perp^2 + (1 - v_d^2) u_z^2) \rangle < 1$. At sheet center ($T = 1.32 \times 10^{-3}$, $|v_d| = 0.03077$), electrons suffer a **`-2.85%`** drift deficit (`0.971492`), ions `-0.13%` (`0.998692`), and net Harris current $J_z$ is **`-1.49%`** low (`0.985091`).
   - **Fix (`--fix_jrel 1`):** Exact relativistic Harris pair weights $w_\pm = (n/\mathrm{ppc})(1 \pm \mathbf{v}_d \cdot \mathbf{v}_{\mathrm{rest}})$, preserving exact pair neutrality ($w_+ + w_- = 2n/\mathrm{ppc}$) and restoring $\langle \mathbf{v} \rangle = \mathbf{v}_d$ to machine precision (`UNIT_JREL n_ratio = 1`, `rel_err = 4.34e-14`). Because the unperturbed (`pert=0`) $\Delta E_B(t)$ series oscillate over $t = 0\text{–}50$, evaluating only the final snapshot overstates the effect (`-3.493e-5 -> -2.017e-5`, `-42.3%`, at $g=0.25$; `-3.929e-6 -> +3.840e-6` at $g=1.00$). Across the full stored series, `mj=1 + fix_jrel=1` reduces the largest magnetic loss from `-8.110e-5` to `-6.782e-5` (**`-16.4%`**) at $g=0.25$ and from `-2.695e-5` to `-2.006e-5` (**`-25.6%`**) at $g=1.00$ — reducing the breathing by roughly 16% and 26%, not eliminating it (Section 5.2).

5. **`O(1/ppc)` self-heating and heating-contrast sign flip across unity:**
   Consistent with finite-grid PIC self-heating (Langdon 1970), $\Delta E_{\mathrm{tot}}$ halves cleanly from $\mathrm{ppc}=16 \to 32$ (ratios `1.943–2.092` at fixed $t \approx 50$) and hits predominantly electrons and electrostatic `Ee` while leaving $\Delta E_{k,i}$ invariant to $<1\%$. In the archive, $\Delta E_{\mathrm{tot}}/|\Delta E_B|$ reaches **`17.8–41.1%`** ($\mathrm{ppc}=16$) and **`9.3–22.1%`** ($\mathrm{ppc}=32$) at $g=1.00$, **flipping $\Delta E_{k,i}/\Delta E_{k,e}$ from $<1$ (`0.850–0.923`) to $>1$ (`1.011–1.093`) in all four `g=1.00` cases**!

6. **Opposite-pair `t = 0` noise-cancellation jump & extreme-value `jet_max` bias (lines 73–85, 196):**
   At $t = 0$, paired opposite thermal draws cancel `jet_max` to `(0.0000, 0.0004–0.0005)`. By the very first snapshot ($t_1 = 1.56$–$4.68$), electrons drift apart and `jet_max_e` jumps $>130\times$ to `0.0594–0.0657` ($\mathrm{ppc}=32$), `0.0851–0.0940` ($\mathrm{ppc}=16$), accounting for `92–98%` of terminal `jet_max_e` at $L_x = 6$. Cellwise `max |u_x|` scales as $1/\sqrt{\mathrm{ppc}}$ (ratios `1.354–1.421` vs $\sqrt{2}=1.414$) and inflates with box search cell count $M = 11 n_x n_z$ ($\sqrt{2\ln(2M)}$ rises `1.0565x` from $n_x=48$ to $144$). Realization-detrended lag-1 autocorrelation is $|\mathrm{acf}_1| \le 0.078$.
   - **Fix:** Added $z$-averaged `jet_max_zavg`, $3\times 3$-smoothed `jet_max_zsm`, and zero-noise-floor signed Fourier outflow projections `ux_sin1`, `ux_sin2` (`u_out = -ux_sin1` away from $X$ at $x=\pi$), which give `0.0000–0.0004` in uniform 3D noise controls (vs `0.0274–0.0564` for raw `jet_max_e`).

7. **Diagnostic defects (`Ez_sheet_mean`, `flux_range`, staggered `JdotE`, NGP `tail_frame`, unused `Elsasser`):**
   - `Ez_sheet_mean` (line 178) is a global sheet mean (wrong sign at $R_{\mathrm{pk}}$ in 7/8 cases), not $E_z(X) - E_z(O)$.
   - `flux_range` (line 179) misses $m \ge 2$ harmonic reconnection; patched solver reports $z$-averaged `By_m[1..4]`, `psi_XO`, `Ez_XO`, and Hall quadrupole `bz_hall_q`.
   - `JdotE` (line 194) is half-step staggered and gives wrong sign and up to **`7.6x`** wrong magnitude (`c=7`: `-6.51e-4` vs true $\Delta E_{k,e} = +8.61\times 10^{-5}$; `c=2`: `-6.31e-4` vs `+1.29e-4`, ions `-1.69e-4` vs `+1.58e-4`).
   - **Fix:** Patched solver implements the exact midpoint Boris work identity $\Delta E = m(\gamma_1 - \gamma_0) = q\Delta t\,\mathbf{E}\cdot\left[\frac{\mathbf{u}_0+\mathbf{u}_-}{2(\gamma_0+\gamma_-)} + \frac{\mathbf{u}_++\mathbf{u}_1}{2(\gamma_++\gamma_1)}\right]$, achieving **`max_work_err = 6.689e-21`** and **`max_dgamma_split_err = 6.689e-21`** across all 93 runs (vs pre-rotation $\mathbf{v}_-$ bias reaching $+3.56\times 10^{-5}$ / $+37.0\%$ of `work_eperp` in `s2d_ly12_g025_nx144_p64_fix` and $10.3\times$ `work_exact` in `s2d_m100_g100_nx80_p64_fix`).
   - `tail_frame` (line 203) uses nearest-grid-point (NGP) frame subtraction (inflated $+3.9\%$ to $+10.6\%$ over CIC in fixed runs) and overlaps `93–99.9%` with thermal Harris-sheet particles (`tail_up` is only `0.07–0.8%` of `tail_frame` for electrons and `2.6–6.8%` for ions).
   - `Elsasser_plus = Elsasser_minus = 0.0` in all 16,896 snapshots.
   - **Horizon confound:** $t_{\mathrm{end}} = \min(210, L_x / B_0) = \{50.00, 83.32, 116.68, 150.00\}$ mixes $L_x$ with runtime by $3\times$.

---

## 4. Complete 16-Stratum Archive Summary

Normalized rates use $B_{x,\mathrm{asym}}^2 = 0.01164871$ ($R_{\mathrm{pk}}^* = R_{\mathrm{pk}}/B_{x,\mathrm{asym}}^2$); note $R_{\mathrm{pk}}/(B_{x,\mathrm{asym}} V_{A,\mathrm{lobe}}) = 1.1756\,R_{\mathrm{pk}}^*$ and $R_{\mathrm{pk}}/B_0^2 = 0.8089\,R_{\mathrm{pk}}^*$.

| `c` | $L_x$ | $g$ | ppc | $t_{\mathrm{end}}$ | $\Delta E_B$ | $E_{B,p}/|\Delta E_B|$ | $\Delta E_{k,i}$ | $\Delta E_{k,e}$ | $\Delta E_{k,i}/\Delta E_{k,e}$ | $\Delta E_{\mathrm{tot}}/|\Delta E_B|$ | $\Delta F$ | $R_{\mathrm{pk}}^*$ ($t_{\mathrm{pk}}$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 6 | 0.25 | 16 | 50.00 | -8.705e-5 | 26.8% | +4.177e-5 | +4.807e-5 | 0.869 | 12.1% | +0.00197 | 0.0183 (22.7) |
| 0 | 6 | 0.25 | 32 | 50.00 | -8.358e-5 | 27.9% | +4.192e-5 | +4.274e-5 | 0.981 | 6.2% | +0.00187 | 0.0170 (22.7) |
| 1 | 10 | 0.25 | 16 | 83.32 | -1.740e-4 | 25.3% | +9.279e-5 | +8.995e-5 | 1.032 | 10.1% | +0.00414 | 0.0302 (3.9) |
| 1 | 10 | 0.25 | 32 | 83.32 | -1.666e-4 | 26.4% | +9.156e-5 | +7.894e-5 | 1.160 | 5.2% | +0.00414 | 0.0300 (3.9) |
| 2 | 14 | 0.25 | 16 | 116.68 | -2.892e-4 | 26.0% | +1.596e-4 | +1.448e-4 | 1.102 | 8.8% | +0.00601 | 0.0250 (56.5) |
| 2 | 14 | 0.25 | 32 | 116.68 | -2.796e-4 | 26.8% | +1.579e-4 | +1.292e-4 | 1.222 | 4.6% | +0.00577 | 0.0276 (56.5) |
| 3 | 18 | 0.25 | 16 | 150.00 | -3.981e-4 | 29.3% | +2.261e-4 | +1.934e-4 | 1.169 | 8.2% | +0.00705 | 0.0135 (58.6) |
| 3 | 18 | 0.25 | 32 | 150.00 | -3.856e-4 | 30.2% | +2.238e-4 | +1.722e-4 | 1.299 | 4.2% | +0.00701 | 0.0157 (58.6) |
| 4 | 6 | 1.00 | 16 | 50.00 | -2.406e-5 | 96.8% | +1.102e-5 | +1.297e-5 | 0.850 | 41.1% | +0.00083 | 0.0158 (16.4) |
| 4 | 6 | 1.00 | 32 | 50.00 | -2.200e-5 | 105.9% | +1.112e-5 | +1.052e-5 | 1.057 | 22.1% | +0.00082 | 0.0173 (16.4) |
| 5 | 10 | 1.00 | 16 | 83.32 | -7.072e-5 | 62.2% | +3.629e-5 | +3.932e-5 | 0.923 | 23.3% | +0.00295 | 0.0232 (11.7) |
| 5 | 10 | 1.00 | 32 | 83.32 | -6.748e-5 | 65.2% | +3.625e-5 | +3.317e-5 | 1.093 | 11.8% | +0.00291 | 0.0231 (11.7) |
| 6 | 14 | 1.00 | 16 | 116.68 | -1.212e-4 | 61.9% | +6.255e-5 | +6.910e-5 | 0.905 | 19.3% | +0.00420 | 0.0187 (49.2) |
| 6 | 14 | 1.00 | 32 | 116.68 | -1.163e-4 | 64.6% | +6.176e-5 | +5.925e-5 | 1.042 | 9.9% | +0.00382 | 0.0192 (49.2) |
| 7 | 18 | 1.00 | 16 | 150.00 | -1.712e-4 | 68.0% | +8.791e-5 | +9.978e-5 | 0.881 | 17.8% | +0.00452 | 0.0119 (82.0) |
| 7 | 18 | 1.00 | 32 | 150.00 | -1.652e-4 | 70.5% | +8.704e-5 | +8.610e-5 | 1.011 | 9.3% | +0.00451 | 0.0140 (82.0) |

At fixed $t \approx 50$ ($\mathrm{ppc}=32$), the unbalanced perturbation forces $\Delta F$ **negative** at $L_x = 18$ (`c=3`: `-0.00114`, `c=7`: `-0.00005`) while driving $\Delta E_{k,i}/\Delta E_{k,e}$ up to `1.932` (`c=3`) and `2.722` (`c=7`). Welch tests ($\mathrm{ppc}=32$, terminal) confirm strong guide-field suppression of $\Delta F$ (`t = +12.43` to `+18.53`) and $|\Delta E_B|$ (`t = -209.4` to `-681.6`).

**High-energy spectra (`E >= 0.006`, `h >= 1e-6`, $\mathrm{ppc}=32$): no nonthermal tail detected in this energy range.** Across all **16/16** archive spectra (both species, all 8 cases), only **4 or 5 energy bins** (`E = 0.00649–0.01540` or `0.00649–0.02054`, spanning `0.375–0.500` decades) pass the threshold. At $t = t_{\mathrm{end}}$, Maxwell-Boltzmann fits yield $R^2 = 0.99973$–$1.00000$ ($T_i = 1.503$–$1.565 \times 10^{-3}$, $T_e = 1.099$–$1.324 \times 10^{-3}$) versus power-law $R^2 = 0.97052$–$0.98213$ ($p = 7.24$–$9.73$). However, the **$t = 0$ archive spectra pass the exact same test equally well**: 4 or 5 bins (`0.375–0.500` decades), Maxwell-Boltzmann $R^2 = 0.99979$–$0.99993$ versus power-law $R^2 = 0.97297$–$0.97984$ (and `ppc = 16` behaves identically: `4–5` bins, `MB R^2 = 0.99980–1.00000` at $t=0$ and `0.99962–1.00000` at $t=t_{\mathrm{end}}$). Fixed 2D $\mathrm{ppc}=64$ runs (`s2d_g025/g100_nx144_p64_spec`) show the same pattern (`4` bins at $t=0$: `MB R^2 = 0.99916–0.99994`, `PL R^2 = 0.97502–0.98260`; `4–5` bins at $t=t_{\mathrm{end}}$: `MB R^2 = 0.99945–0.99995`, `PL R^2 = 0.96119–0.98229`). Thus, these fits support only **no tail detected in `E = 0.00649–0.02054`**, not a general exclusion of nonthermal tails outside this narrow range or below `h = 1e-6`. Note also that the 512-run archive records only unsigned extreme-value `jet_max` and contains **no signed outflow diagnostic** (`ux_sin1`, `jet_max_zavg`, `jet_max_zsm`, `bz_hall_q`).

---

## 5. Controlled 3D and 2D Verification Suite (93 Runs)

All 93 runs executed cleanly (`FAIL = 0`, `max_work_err <= 6.689e-21`, `max_dgamma_split_err <= 6.689e-21`) and are archived in `data/controls.json.gz`.

### 5.1 Perturbation-Seed Ablation (3D `Lx = 18`, `t = 45`, `ppc = 32` & 2D `Lx = 32`, `t = 150`, `ppc = 64`)

| Run | $\Delta E_B$ | $\Delta E_{k,i}$ | $\Delta E_{k,e}$ | $i/e$ | $\Delta E_{\mathrm{tot}}/|\Delta E_B|$ | $\Delta F$ | $E_{z,XO}^{\mathrm{pk}*}$ | $u_{\mathrm{out,sep\ max}}(i, e)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `c3_3d_p32_orig_t45` | -1.797e-4 | +1.165e-4 | +6.335e-5 | 1.840 | 2.8% | -0.00094 | 0.5570 | (0.0110, 0.0140) |
| `c3_3d_p32_jp_t45` | -1.831e-4 | +1.225e-4 | +6.176e-5 | 1.983 | 2.6% | +0.00030 | 0.1203 | (0.0112, 0.0133) |
| `c3_3d_p32_pm1_t45` | -4.526e-5 | +2.387e-5 | +2.234e-5 | 1.068 | 10.2% | +0.00043 | 0.0934 | (0.0039, 0.0044) |
| `c3_3d_p32_fix_t45` | -2.859e-5 | +1.521e-5 | +1.419e-5 | 1.071 | 15.9% | +0.00043 | 0.0859 | (0.0038, 0.0044) |
| `c3_3d_p32_fixe1_t45` | -2.860e-5 | +1.519e-5 | +1.421e-5 | 1.069 | 16.0% | +0.00064 | 0.0717 | (0.0038, 0.0044) |
| `c7_3d_p32_orig_t45` | -7.996e-5 | +5.766e-5 | +2.047e-5 | 2.816 | 5.0% | -0.00018 | 0.4921 | (0.0097, 0.0115) |
| `c7_3d_p32_fix_t45` | -8.968e-6 | +5.858e-6 | +2.470e-6 | 2.372 | 49.2% | +0.00016 | 0.1105 | (0.0033, 0.0041) |
| `s2d_g025_nx256_p64_orig` | -8.740e-4 | +5.828e-4 | +3.123e-4 | 1.866 | 3.7% | -0.00001 | 0.7736 | (0.0228, 0.0270) |
| `s2d_g025_nx256_p64_fix` | -7.305e-5 | +4.573e-5 | +4.997e-5 | 0.915 | 43.2% | +0.00438 | 0.1676 | (0.0049, 0.0063) |
| `s2d_g100_nx256_p64_orig` | -4.186e-4 | +2.609e-4 | +1.732e-4 | 1.507 | 6.9% | +0.00066 | 0.6456 | (0.0197, 0.0216) |
| `s2d_g100_nx256_p64_fix` | -2.180e-5 | +1.709e-5 | +2.338e-5 | 0.731 | 134.5% | +0.00161 | 0.4977 | (0.0036, 0.0044) |

In the `c=3` ($L_x = 18, g = 0.25, t = 45, \mathrm{ppc} = 32$) stepwise ablation, adding `J_pert` alone (`c3_3d_p32_jp_t45`) gives $\Delta E_B = -1.831 \times 10^{-4}$ versus $-1.797 \times 10^{-4}$ originally (`0.98x`, i.e., **no** reduction in $|\Delta E_B|$, $+1.9\%$) and leaves $u_{\mathrm{out}}$ nearly unchanged (`(0.0110, 0.0140) -> (0.0112, 0.0133)`). Its effect is confined to suppressing the early inductive $E_z$ transient (`Ez_XO*` at $t = 3$: `-0.0964 -> +0.0086`; peak $|E_{z,XO}^*|$: `0.5570 -> 0.1203`, `4.63x`) and changing $\Delta F(t=45)$ from `-0.00094` to `+0.00030` (note $\Delta F(t)$ still stays negative through $t = 27$). The drop to $\Delta E_B = -4.526 \times 10^{-5}$ (`3.97x` below `orig`, `4.05x` below `jp`) and $u_{\mathrm{out}} = (0.0039, 0.0044)$ appears **only when `pert_mode = 1` is added** (`c3_3d_p32_pm1_t45`), which weakens the seed itself by **`3.00x` in $B_{x,\mathrm{pert}}$** (`0.2400 -> 0.0800`) and **`9.00x` in $E_{B,\mathrm{pert}}$** (`1.165e-4 -> 1.294e-5`). Adding `mj=1 + fix_jrel=1` (`c3_3d_p32_fix_t45`) yields a further `1.58x` drop to `-2.859e-5` (`6.29x` below `orig`). Consistent with this, at $L_x = 6$ (where `pert_mode = 1` equals `pert_mode = 0`), `J_pert` alone leaves $|\Delta E_B|$ unchanged (`c=0`: `-8.413e-5 -> -8.390e-5`; `c=4`: `-2.187e-5 -> -2.090e-5`) while reducing `c=0` early $E_{z,XO}^*$ (`t = 3.12`: `-0.3717 -> -0.0104`; peak `0.3717 -> 0.0716`, `5.19x`).

Thus, the **`6.29x`** (`c=3`), **`8.92x`** (`c=7`), **`11.96x`** (2D $L_x=32, g=0.25$), and **`19.20x`** (2D $L_x=32, g=1.00$) reductions in $|\Delta E_B|$ (and `2.8–5.5x` reductions in separate-species time-max outflow $u_{\mathrm{out,sep\ max}}$; exact `2.83–5.50x`, with common-time peak-electron-outflow ratios $u_i/u_e = 0.714$–$0.894$) come **mainly from the weaker seed** (`pert_mode = 1`: `3.00x` lower $B_{x,\mathrm{pert}}$ and `9.00x` lower $E_{B,\mathrm{pert}}$ at $L_x = 18$; `5.33x` lower $B_{x,\mathrm{pert}}$ and `28.44x` lower $E_{B,\mathrm{pert}}$ at $L_x = 32$), with `mj=1 + fix_jrel=1` providing the secondary reduction (standalone `jp`/`pm1` ablations were run only for `c=3`, and `jp` alone for `c=0` and `c=4`). Here $u_{\mathrm{out,sep\ max}}$ denotes $\max_t(-u_{x,\sin 1})$ taken separately for each species, often at different snapshots (see Section 5.3). Comparing `c3_3d_p32_fix_t45` with `fixe1` (`e = 1.0`) confirms the $0.15\cos z$ modulation changes energetics by $<0.2\%$.

### 5.2 3D Equilibrium Breathing, `ppc` Convergence, and Pure-Noise 3D Modes

- **Unperturbed Harris breathing (`pert = 0`, 3D `ppc = 32`, `t = 0..50`, 17 snapshots):** All stored $\Delta E_B(t)$ series oscillate, so comparing only the last snapshot ($t = 50$) overstates the effect (`-3.493e-5 -> -2.017e-5`, `-42.3%`, at $g=0.25$; `-3.929e-6 -> +3.840e-6` at $g=1.00$, where `mjjr` rebounds positive at $t = 50$). Across the full stored series, `mj=1 + fix_jrel=1` reduces the largest magnetic loss by **`16.4%`** (~`16%`) at $g = 0.25$ and **`25.6%`** (~`26%`) at $g = 1.00$ — the breathing is reduced, **not eliminated**:

  | Run | $\Delta E_{B,\min}$ ($t_{\min}$) | $\Delta E_{B,\max}$ ($t_{\max}$) | Peak-to-peak | Mean | RMS | $\Delta E_B(t=50)$ (last snap) |
  |---|---:|---:|---:|---:|---:|---:|
  | `p0_3d_g025_p32_orig` | -8.110e-5 (25.00) | 0.000e+0 (0.00) | 8.110e-5 | -3.921e-5 | 4.582e-5 | -3.493e-5 |
  | `p0_3d_g025_p32_mj` | -7.095e-5 (28.12, -12.5%) | 0.000e+0 (0.00) | 7.095e-5 (-12.5%) | -2.998e-5 (-23.5%) | 3.784e-5 (-17.4%) | -2.312e-5 (-33.8%) |
  | `p0_3d_g025_p32_mjjr` | -6.782e-5 (28.12, -16.4%) | 0.000e+0 (0.00) | 6.782e-5 (-16.4%) | -2.784e-5 (-29.0%) | 3.600e-5 (-21.4%) | -2.017e-5 (-42.3%) |
  | `p0_3d_g100_p32_orig` | -2.695e-5 (18.76) | 0.000e+0 (0.00) | 2.695e-5 | -1.342e-5 | 1.568e-5 | -3.929e-6 |
  | `p0_3d_g100_p32_mjjr` | -2.006e-5 (21.88, -25.6%) | +3.840e-6 (50.00) | 2.390e-5 (-11.3%) | -6.500e-6 (-51.6%) | 9.921e-6 (-36.7%) | +3.840e-6 |
- **3D `ppc = 16 -> 32 -> 64 -> 96` (`t = 50`; `t = 45` at `ppc = 96`, fixed):**
  - `c=0` ($g = 0.25$): $\Delta E_{\mathrm{tot}}/|\Delta E_B| = 15.5\% \to 8.0\% \to 4.4\% \to 2.6\%$; $\Delta E_{k,i}/\Delta E_{k,e}$ flips **`0.870 -> 0.970 -> 1.060 -> 1.095`**; `work_epar_e / work_exact_e` falls `19.7% -> 15.2% -> 14.2% -> 11.6%`.
  - `c=4` ($g = 1.00$): $\Delta E_{\mathrm{tot}}/|\Delta E_B| = 74.3\% \to 39.7\% \to 21.9\% \to 12.9\%$; $\Delta E_{k,i}/\Delta E_{k,e}$ climbs **`1.585 -> 1.673 -> 2.670 -> 2.705`**; `work_epar_e / work_exact_e` drops `124.7% -> 100.0% -> 109.9% -> 74.0%`.
  - In 2D $L_x = 6, t = 150$, raising `ppc = 64 -> 128` flips `i/e` from `0.768 -> 0.995` ($g=0.25$) and **`0.450 -> 1.025`** ($g=1.00$).
- **All 3D ($k_z > 0$) field energy is $O(1/\mathrm{ppc})$ shot noise:** across `ppc = 16, 32, 64, 96`, `Eb_kz_gt0` drops `2.094e-6 -> 1.023e-6 -> 5.000e-7 -> 3.247e-7` (`c=0`) and `3.545e-6 -> 1.691e-6 -> 8.410e-7 -> 5.842e-7` (`c=4`); `Ee_kz_gt0` similarly scales strictly as $1/\mathrm{ppc}$ (`5.670e-6 -> 8.977e-7` and `7.615e-6 -> 1.240e-6`).
- **Grid spacing & mass ratio:** Halving $\Delta x = 0.125 \to 0.0625$ (`s2d_dx0625`, $\Delta t = 0.02$) cuts the normalized self-heating rate $\Delta E_{\mathrm{tot}}\cdot\mathrm{ppc}/t$ by **`4.79x`** ($g=0.25$: `1.296e-5 -> 2.707e-6`) and **`4.40x`** ($g=1.00$: `1.220e-5 -> 2.769e-6`). At $m_i/m_e = 100$ (`c0_3d_p32_m100_fix`), `Eb_kz_gt0` rises to `8.06e-6` and `i/e` shifts to `1.919` (vs `0.970` at $m_i/m_e = 25$), while raw `jet_max_e` nearly doubles (`0.071 -> 0.137`) due to higher $v_{th,e}$ despite `u_out,e` changing only `0.0050 -> 0.0069`.

### 5.3 Outflow Timing (Separate Time Maxima vs Common Time) and `Ly = 6 -> 12` Initial-Flux Confound

Because the 512-run archive records only unsigned extreme-value `jet_max` and has **no signed outflow diagnostic** (`ux_sin1`, `jet_max_zavg`, `jet_max_zsm`, `bz_hall_q`), the outflow-coupling finding below applies **only to the single-realization fixed-solver control runs** (`data/controls.json.gz`), not directly to the archive ensemble.

**Separate time maxima vs common-time outflow ratios.** In `verify.py`, the summary quantities `u_out_i` and `u_out_e` are defined as `max_t(-ux_sin1)` **taken separately for each species over the full run**, often at different snapshots (`0/4` `Ly = 12` runs, `3/6` `Ly = 6, g = 0.25` runs, `0/6` `Ly = 6, g = 1.00` runs, and `3/8` 3D `c0..c7, ppc = 32` fixed controls share the same peak snapshot). In Revision 1, those separate time maxima for `Ly = 6` were mislabelled as values at `t = 150`, and the `Ly = 12` separate-max ratio `0.813–1.076` combined different snapshots (for example, `s2d_ly12_g100_nx80_p64_fix` peaks in ions at `t = 75.00` and in electrons at `t = 37.52`).

The table below reports **both** separate time maxima (with their snapshot times) and common-time ratios taken at one shared snapshot — at **peak electron outflow** ($t = t_{e,\max}$, plus $t = t_{i,\max}$ for reference) and at the **final snapshot** ($t = t_{\mathrm{end}}$, which is `150.00` for all 2D runs) — all normalized by $V_{A,\mathrm{lobe}}$ (`0.091805` at $L_y = 6$, `0.118019` at $L_y = 12$). Note also that in `data/solve_fixed.cpp.gz` (line 411), `bz_hall_q` is already divided by $B_0$ (`2 * bz_hall_q / (nq * B0)`), so the Hall quadrupole amplitudes listed below are $|\delta B_z^{\mathrm{quad}}|/B_0$ (`<= 0.0039` in 2D $L_y = 6$, `<= 0.0030` in 2D $L_y = 12$, `<= 0.0014` in 3D `ppc = 32` including `t = 120` runs, and `<= 0.0026` in 3D `ppc = 16`).

| Run | $L_x$ | $L_y$ | $g$ | $t_{\mathrm{end}}$ | $u_{i,\max}$ ($t_{i,\max}$) | $u_{e,\max}$ ($t_{e,\max}$) | $R_{\mathrm{sep}}$ | $u_i(t_{e,\max})$ | $u_e(t_{e,\max})$ | $R(t_{e,\max})$ | $R(t_{i,\max})$ ($t_{i,\max}$) | $u_i(t_{\mathrm{end}})$ | $u_e(t_{\mathrm{end}})$ | $R(t_{\mathrm{end}})$ | `\|bz_hall_q\|` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `s2d_g025_nx48_p64_fix` | 6 | 6 | 0.25 | 150.00 | 0.0371 (25.00) | 0.0495 (25.00) | 0.750 | 0.0371 | 0.0495 | 0.750 | 0.750 (25.00) | +0.0027 | +0.0047 | +0.577 | 0.0039 |
| `s2d_g025_nx80_p64_fix` | 10 | 6 | 0.25 | 150.00 | 0.0498 (43.76) | 0.0559 (43.76) | 0.891 | 0.0498 | 0.0559 | 0.891 | 0.891 (43.76) | **-0.0046** | **-0.0013** | +3.615 | 0.0019 |
| `s2d_g025_nx112_p64_fix` | 14 | 6 | 0.25 | 150.00 | 0.0503 (62.52) | 0.0593 (62.52) | 0.848 | 0.0503 | 0.0593 | 0.848 | 0.848 (62.52) | +0.0077 | **-0.0023** | -3.408 | 0.0014 |
| `s2d_g025_nx144_p64_fix` | 18 | 6 | 0.25 | 150.00 | 0.0524 (75.00) | 0.0645 (68.76) | 0.812 | 0.0510 | 0.0645 | 0.791 | 0.907 (75.00) | +0.0292 | +0.0352 | +0.831 | 0.0021 |
| `s2d_g025_nx192_p64_fix` | 24 | 6 | 0.25 | 150.00 | 0.0522 (112.48) | 0.0676 (100.00) | 0.772 | 0.0513 | 0.0676 | 0.759 | 0.880 (112.48) | +0.0450 | +0.0458 | +0.984 | 0.0006 |
| `s2d_g025_nx256_p64_fix` | 32 | 6 | 0.25 | 150.00 | 0.0533 (150.00) | 0.0689 (112.48) | 0.774 | 0.0492 | 0.0689 | 0.714 | 0.932 (150.00) | +0.0533 | +0.0572 | +0.932 | 0.0006 |
| `s2d_g100_nx48_p64_fix` | 6 | 6 | 1.00 | 150.00 | 0.0331 (50.00) | 0.0438 (62.52) | 0.756 | 0.0272 | 0.0438 | 0.621 | 2.304 (50.00) | +0.0039 | +0.0049 | +0.804 | 0.0030 |
| `s2d_g100_nx80_p64_fix` | 10 | 6 | 1.00 | 150.00 | 0.0377 (93.76) | 0.0488 (87.48) | 0.773 | 0.0372 | 0.0488 | 0.762 | 1.190 (93.76) | **-0.0097** | **-0.0162** | +0.599 | 0.0029 |
| `s2d_g100_nx112_p64_fix` | 14 | 6 | 1.00 | 150.00 | 0.0367 (131.24) | 0.0467 (62.52) | 0.786 | 0.0321 | 0.0467 | 0.687 | 2.628 (131.24) | +0.0222 | +0.0179 | +1.244 | 0.0019 |
| `s2d_g100_nx144_p64_fix` | 18 | 6 | 1.00 | 150.00 | 0.0387 (62.52) | 0.0493 (131.24) | 0.786 | 0.0348 | 0.0493 | 0.706 | 0.926 (62.52) | +0.0366 | +0.0197 | +1.860 | 0.0014 |
| `s2d_g100_nx192_p64_fix` | 24 | 6 | 1.00 | 150.00 | 0.0397 (81.24) | 0.0574 (93.76) | 0.692 | 0.0376 | 0.0574 | 0.654 | 0.881 (81.24) | +0.0309 | +0.0430 | +0.718 | 0.0017 |
| `s2d_g100_nx256_p64_fix` | 32 | 6 | 1.00 | 150.00 | 0.0390 (93.76) | 0.0481 (87.48) | 0.811 | 0.0380 | 0.0481 | 0.790 | 0.998 (93.76) | +0.0336 | +0.0313 | +1.071 | 0.0013 |
| `s2d_ly12_g025_nx80_p64_fix` | 10 | 12 | 0.25 | 150.00 | 0.0851 (50.00) | 0.1008 (43.76) | 0.844 | 0.0843 | 0.1008 | 0.836 | 0.873 (50.00) | +0.0069 | +0.0189 | **+0.366** | 0.0022 |
| `s2d_ly12_g025_nx144_p64_fix` | 18 | 12 | 0.25 | 150.00 | 0.0988 (68.76) | 0.1216 (81.24) | 0.813 | 0.0965 | 0.1216 | 0.793 | 0.858 (68.76) | +0.0564 | +0.0533 | +1.059 | 0.0030 |
| `s2d_ly12_g100_nx80_p64_fix` | 10 | 12 | 1.00 | 150.00 | 0.0900 (75.00) | 0.0837 (37.52) | 1.076 | 0.0707 | 0.0837 | 0.846 | 1.395 (75.00) | +0.0131 | +0.0067 | **+1.959** | 0.0029 |
| `s2d_ly12_g100_nx144_p64_fix` | 18 | 12 | 1.00 | 150.00 | 0.1061 (125.00) | 0.1046 (137.48) | 1.014 | 0.0948 | 0.1046 | 0.906 | 1.113 (125.00) | +0.0841 | +0.0828 | +1.015 | 0.0018 |
| `c0_3d_p32_fix` | 6 | 6 | 0.25 | 50.00 | 0.0404 (28.12) | 0.0546 (21.88) | 0.741 | 0.0372 | 0.0546 | 0.682 | 0.997 (28.12) | +0.0097 | +0.0124 | +0.782 | 0.0013 |
| `c1_3d_p32_fix_t83` | 10 | 6 | 0.25 | 83.32 | 0.0480 (41.68) | 0.0558 (36.44) | 0.860 | 0.0479 | 0.0558 | 0.857 | 0.876 (41.68) | +0.0205 | +0.0226 | +0.905 | 0.0007 |
| `c2_3d_p32_fix_t50` | 14 | 6 | 0.25 | 50.00 | 0.0467 (50.00) | 0.0576 (50.00) | 0.810 | 0.0467 | 0.0576 | 0.810 | 0.810 (50.00) | +0.0467 | +0.0576 | +0.810 | 0.0003 |
| `c3_3d_p32_fix_t45` | 18 | 6 | 0.25 | 45.00 | 0.0411 (45.00) | 0.0477 (45.00) | 0.862 | 0.0411 | 0.0477 | 0.862 | 0.862 (45.00) | +0.0411 | +0.0477 | +0.862 | 0.0002 |
| `c4_3d_p32_fix` | 6 | 6 | 1.00 | 50.00 | 0.0309 (50.00) | 0.0317 (12.52) | 0.976 | 0.0228 | 0.0317 | 0.721 | 1.267 (50.00) | +0.0309 | +0.0244 | +1.267 | 0.0010 |
| `c5_3d_p32_fix_t83` | 10 | 6 | 1.00 | 83.32 | 0.0367 (31.24) | 0.0418 (26.04) | 0.879 | 0.0348 | 0.0418 | 0.832 | 1.258 (31.24) | +0.0358 | +0.0341 | +1.051 | 0.0010 |
| `c6_3d_p32_fix_t50` | 14 | 6 | 1.00 | 50.00 | 0.0366 (43.76) | 0.0439 (40.64) | 0.833 | 0.0363 | 0.0439 | 0.827 | 0.878 (43.76) | +0.0364 | +0.0386 | +0.944 | 0.0006 |
| `c7_3d_p32_fix_t45` | 18 | 6 | 1.00 | 45.00 | 0.0356 (45.00) | 0.0441 (45.00) | 0.806 | 0.0356 | 0.0441 | 0.806 | 0.806 (45.00) | +0.0356 | +0.0441 | +0.806 | 0.0005 |

Summary of ranges:
- **Separate time maxima** (`max_t(-ux_sin1)` per species): `Ly = 6, g = 0.25`: $u_{i,\max} = 0.0371$–$0.0533$, $u_{e,\max} = 0.0495$–$0.0689\,V_{A,\mathrm{lobe}}$, $R_{\mathrm{sep}} = 0.750$–$0.891$; `Ly = 6, g = 1.00`: $0.0331$–$0.0397$, $0.0438$–$0.0574\,V_{A,\mathrm{lobe}}$, $R_{\mathrm{sep}} = 0.692$–$0.811$; `Ly = 12`: $0.0851$–$0.1061$, $0.0837$–$0.1216\,V_{A,\mathrm{lobe}}$, $R_{\mathrm{sep}} = 0.813$–$1.076$; 3D `c0..c7, ppc = 32`: $R_{\mathrm{sep}} = 0.741$–$0.976$.
- **At `t = 150` (2D terminal snapshot):** the jets have largely decayed or reversed in the shorter boxes. At `Ly = 6, Lx = 10, g = 0.25` (`s2d_g025_nx80_p64_fix`), **both species reverse flow** (`-0.0046`, `-0.0013` $V_{A,\mathrm{lobe}}$, making the ratio `+3.615` from two negative values); `Ly = 6, Lx = 10, g = 1.00` also reverses in both species (`-0.0097`, `-0.0162` $V_{A,\mathrm{lobe}}$), and `Ly = 6, Lx = 14, g = 0.25` reverses in electrons (`+0.0077`, `-0.0023` $V_{A,\mathrm{lobe}}$, ratio `-3.408`). For `Ly = 12`, the `t = 150` ratios span **`0.366–1.959`** (about `0.37` to `1.96`), much wider than the separate-max `0.813–1.076`. For 3D `c0..c7, ppc = 32` at $t = t_{\mathrm{end}}$, ratios span `0.782–1.267`.
- **Common time at peak electron outflow ($t = t_{e,\max}$):** basing the coupling diagnosis on one shared snapshot while the electron outflow is strongest yields:
  - `Ly = 12` (4 runs): $u_i/u_e =$ **`0.793–0.906`** (about `0.79` to `0.91`), with $u_i = 0.0707$–$0.0965$ and $u_e = 0.0837$–$0.1216\,V_{A,\mathrm{lobe}}$.
  - `Ly = 6, g = 0.25` (6 runs): $u_i/u_e =$ **`0.714–0.891`**, with $u_i = 0.0371$–$0.0513$ and $u_e = 0.0495$–$0.0689\,V_{A,\mathrm{lobe}}$.
  - `Ly = 6, g = 1.00` (6 runs): $u_i/u_e =$ **`0.621–0.790`**, with $u_i = 0.0272$–$0.0380$ and $u_e = 0.0438$–$0.0574\,V_{A,\mathrm{lobe}}$.
  - 3D `c0..c7, ppc = 32` (8 runs): $u_i/u_e =$ **`0.682–0.862`**.
  It is these **common-time peak-electron-outflow ratios** (`0.621–0.906` across all 24 runs above, `0.793–0.906` at `Ly = 12`) that support describing these single-realization fixed-solver control runs as **weakly ion-coupled sub-Alfvénic tearing** rather than strongly decoupled electron-only reconnection ($u_{e,\mathrm{out}} \gg u_{i,\mathrm{out}}$). At `t = t_i,max`, ions slightly exceed electrons in several runs (`0.858–1.395` at `Ly = 12`, `0.806–1.267` in 3D).

**`Ly = 6 -> 12` comparison is confounded by doubled seed $B_y$ and initial flux $F(0)$ under `pert_mode = 1`.** In `data/solve_fixed.cpp.gz` (lines 165–168), `pert_mode = 1` fixes $p_{bx} = p = 0.08$ and sets $p_{by} = p (k_x / k_y)$. Because $k_y = 2\pi / L_y$, doubling $L_y$ from `6` to `12` halves $k_y$, which **doubles $p_{by}$ (`2.000x`)** and **doubles the initial flux range $F(0)$** (`0.01811 -> 0.03646` at $L_x = 10$ and `0.01816 -> 0.03655` at $L_x = 18$; exact factor `2.0129x` $= 2\exp[-\frac{1}{2}\Delta x^2(k_{y,12}^2 - k_{y,6}^2)]$ due to slightly weaker Gaussian damping at smaller $k_y$) in **all four pairs**. The perturbation magnetic energy $\Delta E_{B,\mathrm{pert}}$ also rises by `1.794x` ($L_x = 10$) and `1.300x` ($L_x = 18$).

| Pair (`Ly = 6 -> 12`) | $p_{by}$ | $\Delta E_{B,\mathrm{pert}}$ | $F(0)$ | Raw $\Delta F$ | Normalized $\Delta F / F(0)$ | $\Delta E_{k,i}/\Delta E_{k,e}$ |
|---|---:|---:|---:|---:|---:|---:|
| $g=0.25$, $L_x=10$ | 0.04800 -> 0.09600 (2.000x) | 1.567e-05 -> 2.811e-05 (1.794x) | 0.01811 -> 0.03646 (2.013x) | +0.00629 -> +0.02795 (**4.44x**) | 0.3474 -> 0.7666 (**2.21x**) | 0.823 -> 1.103 |
| $g=0.25$, $L_x=18$ | 0.02667 -> 0.05333 (2.000x) | 1.280e-05 -> 1.664e-05 (1.300x) | 0.01816 -> 0.03655 (2.013x) | +0.00866 -> +0.01925 (**2.22x**) | 0.4769 -> 0.5268 (**1.10x**) | 0.899 -> 1.267 |
| $g=1.00$, $L_x=10$ | 0.04800 -> 0.09600 (2.000x) | 1.567e-05 -> 2.811e-05 (1.794x) | 0.01811 -> 0.03646 (2.013x) | +0.00446 -> +0.01997 (**4.47x**) | 0.2465 -> 0.5476 (**2.22x**) | 0.695 -> 0.912 |
| $g=1.00$, $L_x=18$ | 0.02667 -> 0.05333 (2.000x) | 1.280e-05 -> 1.664e-05 (1.300x) | 0.01816 -> 0.03655 (2.013x) | +0.00369 -> +0.01436 (**3.89x**) | 0.2031 -> 0.3930 (**1.93x**) | 0.781 -> 1.231 |

Relative to the initial flux $F(0)$, the normalized gain $\Delta F / F(0)$ is only **`1.10–2.22x`** (exact `1.1045–2.2216x`), **not** `2.22–4.47x`. Although doubling $L_y$ analytically lowers $\beta_{\mathrm{tot,lobe}}(B_x)$ from `0.359807` to `0.112410` (and raises $V_{A,\mathrm{lobe}}$ from `0.091805` to `0.118019`), **we do not attribute the larger $\Delta F$, $u_{\mathrm{out}}$, or $\Delta E_{k,i}/\Delta E_{k,e}$ shift to removing the lobe-$\beta$ inflation**, because the same change also doubled seed $B_y$ and $F(0)$, and no `Ly = 12` control runs with matched initial flux were added.

Thus, within these single-realization fixed-solver control runs, neither the `Ly = 6` nor the `Ly = 12` cases enter the strongly decoupled electron-only regime ($u_{e,\mathrm{out}} \gg u_{i,\mathrm{out}}$, $L \lesssim \text{few } d_i$, $\delta \sim d_e$) characterized in Phan et al. (2018), Sharma Pyakurel et al. (2019), Califano et al. (2020), and Guan et al. (2023); nor do they reach the canonical steady-state collisionless rate $R \sim 0.1$ (Birn et al. 2001; Liu et al. 2017) or test the turbulent cascade partition $\varepsilon_{\mathrm{rec}}/\varepsilon$ (Stawarz et al. 2019, 2024; Li et al. 2025; Payne et al. 2025; Espinoza-Troni et al. 2026).

---

## 6. Explicit Scope Limits

- No sustained 3D turbulence, no site-by-site electron-only vs ion-coupled event classifier, and no total cascade dissipation rate $\varepsilon$ or $\varepsilon_{\mathrm{rec}}/\varepsilon$ estimate.
- Short, compressed periodic boxes ($L_x = 6$–$18\,d_i$, $L_y = 6\,d_i$, $L_z = 1.5\,d_i$; $L_y = 12$ and $L_x = 32$ checked in 2D only), low magnetization ($B_0 = 0.12$, $\sigma_i = 0.0144$), thick sheet ($\delta = 0.65\,d_i = 3.25\,d_e$), low mass ratio ($m_i/m_e = 25$, checked at $100$), and coarse Debye resolution ($\Delta x/\lambda_{De,\mathrm{up}} = 6.59$).
- Single realization per control run (`rep = 0` for $\mathrm{ppc}=16$, `rep = 1` for $\mathrm{ppc} \ge 32$); ensemble statistics come from the 512-run archive, which lacks any signed outflow diagnostic (`ux_sin1`, `jet_max_zavg`, `jet_max_zsm`, `bz_hall_q`), so the "not electron-only" reading is restricted to the single-realization control runs evaluated at peak electron outflow (late-time outflows at `t = 150` decay or reverse).
- The `Ly = 6 -> 12` 2D comparison is confounded under `pert_mode = 1` because $p_{by} = p(k_x/k_y)$ doubles both the seed $B_y$ and the initial flux range $F(0)$ (`0.0181 -> 0.0365`, `2.013x`) in all four pairs; no `Ly = 12` runs with matched initial flux were added, so the larger $\Delta F$ and $u_{\mathrm{out}}$ are not attributed to removing the lobe-$\beta$ inflation.
- Spectral fits cover only 4–5 bins (`E = 0.00649–0.02054`, `0.375–0.500` decades), where $t = 0$ spectra pass the same test equally well; they establish only "no tail detected in this energy range", not an exclusion of nonthermal tails generally.
- Standalone `J_pert` / `pert_mode = 1` ablations were executed only for `c=3` (`J_pert` alone also for `c=0` and `c=4`), not for `c=7` or `Lx = 32`.
- Full `PC-002658` remains open.

---

## 7. Verified References

All references below were retrieved and verified via the Crossref REST API or arXiv API during this audit.

1. J. E. Stawarz, P. A. Muñoz, N. Bessho et al. (2024), *The Interplay Between Collisionless Magnetic Reconnection and Turbulence*, Space Sci. Rev. 220, https://doi.org/10.1007/s11214-024-01124-8 (https://arxiv.org/abs/2407.20787)
2. J. Espinoza-Troni, G. Arrò, F. Califano, J. E. Stawarz et al. (2026), *Secondary Electron-Only Reconnection Driven by Large Scale Ion-Coupled Reconnection and Electron Kelvin-Helmholtz Instabilities in Hybrid Simulations of Solar Wind Turbulence*, arXiv preprint, https://arxiv.org/abs/2605.11139
3. R. Nakamura, J. L. Burch, J. Birn et al. (2025), *Outstanding Questions and Future Research on Magnetic Reconnection*, Space Sci. Rev. 221, https://doi.org/10.1007/s11214-025-01143-z
4. D. S. Payne, M. Swisdak, J. P. Eastwood et al. (2025), *In-situ observations of the magnetothermodynamic evolution of electron-only reconnection*, Commun. Phys. 8, https://doi.org/10.1038/s42005-025-01948-y
5. T. C. Li, Y.-H. Liu, and Y. Qi (2025), *Magnetic Flux Transport Signatures of Electron-only and Ion-coupled Magnetic Reconnection in Plasma Turbulence*, ApJ 986, 154, https://doi.org/10.3847/1538-4357/add882
6. T. D. Phan, J. P. Eastwood, M. A. Shay et al. (2018), *Electron magnetic reconnection without ion coupling in Earth's turbulent magnetosheath*, Nature 557, 202–206, https://doi.org/10.1038/s41586-018-0091-5
7. P. Sharma Pyakurel, M. A. Shay, T. D. Phan et al. (2019), *Transition from ion-coupled to electron-only reconnection: Basic physics and implications for plasma turbulence*, Phys. Plasmas 26, https://doi.org/10.1063/1.5090403
8. F. Califano, S. S. Cerri, M. Faganello et al. (2020), *Electron-Only Reconnection in Plasma Turbulence*, Front. Phys. 8, https://doi.org/10.3389/fphy.2020.00317
9. Y. Guan, Q. Lu, S. Lu et al. (2023), *Reconnection Rate and Transition from Ion-coupled to Electron-only Reconnection*, ApJ 958, 172, https://doi.org/10.3847/1538-4357/ad05b8
10. J. E. Stawarz, J. P. Eastwood, T. D. Phan et al. (2019), *Properties of the Turbulence Associated with Electron-only Magnetic Reconnection in Earth's Magnetosheath*, ApJL 877, L37, https://doi.org/10.3847/2041-8213/ab21c8
11. A. Mallet (2020), *The onset of electron-only reconnection*, J. Plasma Phys. 86, https://doi.org/10.1017/s0022377819000941
12. J. Birn et al. (2001), *Geospace Environment Modeling (GEM) magnetic reconnection challenge: Resistive tearing, anisotropic pressure and Hall effects*, J. Geophys. Res. 106, 3737–3750, https://doi.org/10.1029/1999ja001001
13. Y.-H. Liu, M. Hesse, F. Guo et al. (2017), *Why does Steady-State Magnetic Reconnection have a Maximum Local Rate of Order 0.1?*, Phys. Rev. Lett. 118, https://doi.org/10.1103/PhysRevLett.118.085101
14. T. D. Phan, M. A. Shay, J. T. Gosling et al. (2013), *Electron bulk heating in magnetic reconnection at Earth's magnetopause: Dependence on the inflow Alfvén speed and magnetic shear*, Geophys. Res. Lett. 40, 4475–4480, https://doi.org/10.1002/grl.50917
15. T. D. Phan, J. F. Drake, M. A. Shay et al. (2014), *Ion bulk heating in magnetic reconnection exhausts at Earth's magnetopause: Dependence on the inflow Alfvén speed and magnetic shear angle*, Geophys. Res. Lett. 41, 7002–7010, https://doi.org/10.1002/2014gl061547
16. M. A. Shay, C. C. Haggerty, T. D. Phan et al. (2014), *Electron heating during magnetic reconnection: A simulation scaling study*, Phys. Plasmas 21, https://doi.org/10.1063/1.4904203
17. C. C. Haggerty, M. A. Shay, J. F. Drake et al. (2015), *The competition of electron and ion heating during magnetic reconnection*, Geophys. Res. Lett. 42, 9657–9665, https://doi.org/10.1002/2015gl065961
18. A. B. Langdon (1970), *Effects of the spatial grid in simulation plasmas*, J. Comput. Phys. 6, 247–267, https://doi.org/10.1016/0021-9991(70)90024-0
