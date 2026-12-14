# ueg-screened-exchange

Code and data for two papers by F. Imoto.

* **Spin paper.** *Low- and high-density asymptotics of RPA-screened second-order exchange in the spin-polarized uniform electron gas*. The [numerical archive](data/BX14974_numerical_data.tar.gz) accompanies the December 2026 revision. The directories `spin/` and `plot_data/spin/` and the guide `REPRODUCE_SPIN.md` document earlier calculations.
* **Mellin-pole paper.** *Revisiting the $r_s$ expansion of the uniform electron gas in $d$ dimensions: $\log r_s$ terms from coincident Mellin poles* (submitted), manuscript version v4.21. See `mpp_checks/`, `mpp_review/`, `mpp_figures/` and the checks in `kernels_checks/` listed in the Mellin-pole table below.

## Revised spin paper (December 2026)

For the revised results, see **Section 6 of the README inside [the archive](data/BX14974_numerical_data.tar.gz)**. For extraction, restoration and figure generation, follow the [commands below](#extract-and-restore-the-numerical-data). The paths in this table are relative to the extracted `BX14974_numerical_data/` directory. You can read all the results in this table before running `restore.py`. The [original submission](#spin-paper-original-submission) has different figure and table numbers.

| Result in the revision | File or directory inside the archive |
|---|---|
| Deterministic quadrature (Sec. V A, Fig. 4, SM Secs. S3 and S9) | `additions/low_density_quadrature/order80.txt` gives the energies in column `E_mRy`, including the rows for 5000 and 200000. |
| Convergence at six densities, including 20000 (SM Sec. S9) | `additions/six_density/verified/six_density_audit.csv` |
| Third term at $r_s=10^7$ (Secs. V A and VII, SM Sec. S9) | In `additions/map_checks/results/low_density_mRy.csv`, select `m=25` and `R=128`. For `map2`, `direct_SE` divided by `SE` gives the 24-fold reduction in standard error. Columns `z_two` and `z_three` compare the energy with the two- and three-term sums. |
| Direct high-density energies (Table II and Fig. 5) | `additions/hd_precision/reports/production/energies.csv` with `scale=2`, `power=25`, `R=256`. Use `scale=4` for the independent check. |
| Final fits and all four covariance matrices (SM Table SVI) | `additions/hd_precision/verified/` contains `fits_final_Ry.csv` and `cov_map{2,4}_{seven,nine}_Ry2.csv`. |
| 16 independent pairs of nine-point fits (Sec. V B, SM Sec. S10) | `additions/r14_replication/tables/contrasts.csv` gives the individual comparisons. In `additions/r14_replication/tables/summary.csv`, use contrast `B-A` and model `three`. |
| BRM comparison (Table III) | `analysis/current/BRM_Table_III.csv` gives the BRM and direct energies, their difference (BRM minus direct) and the source of each direct estimate. |
| Crossings of homogeneous spin states (Sec. VI C, SM Sec. S11) | In `analysis/tables/numerical_summary.json`, select `endpoint_crossings`. The total energy crosses at $r_s=455.98$ and the kite contribution alone at $461.36$. |
| Coefficient quadrature (SM Sec. S8) | `analysis/finite_part_convergence.json` and `analysis/check_finite_part.py` |
| Interpolation coefficients (Eq. 63, SM Table SVIII) | In `models/compact6/coefficients.json`, exponentiate the first four entries of `p` to obtain $q_2,q_4,q_5,q_8$. The last entry is $p_4$ and `b` is $b_{\rm s}$. |
| Interpolation at 38 points excluded from the fit (Sec. VI D, Table V, SM Sec. S12) | `additions/map_checks/results/validation_mRy.csv`. Compare `compact` (Eq. 63) and `brm` with `map2_E` or `map4_E`. |

**High-density fits.** In `analysis/current/final_energies_mRy.csv`, select campaign `hd_precision` for the final high-density fits. The `hd_kit` rows and the covariance files in `additions/map_checks/results/` describe the preliminary fits during revision. The high-density fits in `analysis/tables/numerical_summary.json` also predate the final estimates in SM Table SVI. For nine points at $s=2$, the standard error of $c_{\rm hd}$ is 0.00208 mRy in the final fit and 0.00591 mRy in the preliminary fit. The 16 pairs test sensitivity to sample size. Table SVI reports the individual fits to the final data.

### Extract and restore the numerical data

Start in `ueg-screened-exchange/`. The commands below check the [archive digest](#integrity) and extract the data to a new directory. They require Python 3.9 or later with `lzma`. Allow about 500 MiB for the restored tree in addition to the extracted archive.

```sh
python3 - <<'PY'
from hashlib import sha256
from pathlib import Path
import tarfile

src = Path("data/BX14974_numerical_data.tar.gz")
expected = "2cbe09a2bb65398cd1f4f19ba552f7ec570dff3d2e802c8b9804cba55ff5d0cb"
if sha256(src.read_bytes()).hexdigest() != expected:
    raise SystemExit("Archive checksum mismatch")
dest = Path("../BX14974_check")
dest.mkdir()
with tarfile.open(src, "r:gz") as archive:
    members = (m for m in archive if not Path(m.name).name.startswith("._"))
    options = {"filter": "data"} if hasattr(tarfile, "data_filter") else {}
    archive.extractall(dest, members=members, **options)
PY
cd ../BX14974_check/BX14974_numerical_data
```

At this point the results in the table above are available. For the full set of individual samples, **supply an unused output path**. With the distributed directory name, the default destination in the compact README is the directory you just extracted. Use these two lines in place of its initial restoration example.

```sh
python3 -B restore.py ../BX14974_full
cd ../BX14974_full
```

The script verifies all 88,170 restored files, including `SHA256SUMS`. Follow Section 1 of the restored README for the Python environment and Section 6 for calculations. To rebuild Figs. 4 and 5 and SM Figs. S1–S4, run `python3 -B analysis/current/rebuild_figures.py . ../figures` from **the restored directory** with NumPy, SciPy and Matplotlib installed. The extraction step skips macOS metadata files such as `._*.json`. If an unpacking tool leaves them in the compact directory, the plotting script can read them as input. Restoration excludes these files as well.

For the uniform response in Sec. VI C and SM Sec. S13, use the restored tree. Under `results/corrected_ring/`, runs `hpc_35_ring_transition`, `hpc_36_ring_spin_curvature` and `hpc_37_ring_density_curvature` cover the polarization energies, the spin curvature and the density curvature, respectively. Each run contains `analysis/corrected_ring_report.json`. SM Table SXI reports $K_e$ in mRy per electron. Multiply by the electron density $n$ to obtain the contribution to the inverse compressibility.

<details>
<summary>Check the reported standard errors, inputs to the power calculation and interpolation errors</summary>

Run the following from either the compact or the restored directory. The covariance matrices use Ry² in the order $(c_{\rm hd},c_1,c_2)$. The standard error in mRy is $10^3\sqrt{C_{11}}$. For the two-sided test in SM Sec. S10, use the analytic coefficient under the alternative. Dividing its magnitude by the unrounded standard error gives $\delta \simeq 413$ and $289$ at $s=2$ and 4. The observed ratios 439.9 and 307.8 in SM Sec. S10 use the magnitudes of the fitted coefficients in the numerator.

```sh
python3 -B - <<'PY'
import csv
import math
from pathlib import Path

root = Path("additions")
with (root / "map_checks/results/validation_mRy.csv").open(newline="") as f:
    rows = list(csv.DictReader(f))
assert len(rows) == 38
for s in (2, 4):
    path = root / f"hd_precision/verified/cov_map{s}_nine_Ry2.csv"
    with path.open(newline="") as f:
        c11 = float(next(csv.DictReader(f))["chd"])
    se = 1000 * math.sqrt(c11)
    print(f"s={s}  SE={se:.5f} mRy  delta={0.859445719 / se:.1f}")
    for model in ("compact", "brm"):
        residuals = [float(r[model]) - float(r[f"map{s}_E"]) for r in rows]
        rms = math.sqrt(sum(x*x for x in residuals) / len(rows))
        print(f"  {model}  RMS={rms:.5f} mRy")
PY
```

The RMS errors in mRy per electron are 0.06297 and 0.69713 for the six-parameter formula and BRM at $s=2$, and 0.06199 and 0.69593 at $s=4$.

</details>

<details>
<summary>Check the quadrature for the single logarithm (SM Sec. S8)</summary>

In `analysis/finite_part_convergence.json`, select `c1` and polarization key `"0"` within each entry of `orders`. The two comparisons for $c_1(0)$ use different controls.

| Quantity varied | Entries compared | Absolute difference (Ry) |
|---|---|---:|
| Integration of the angular finite part at fixed order 240 | `original_c1` and `new_c1` at order 240. The second evaluation integrates over $c_k$ analytically. | $2.53\times10^{-12}$ |
| Gauss–Legendre order in the frequency integral | `original_c1` at orders 160 and 240 | $2.29\times10^{-11}$ |

The first row is the check reported in SM Sec. S8 under *High-density coefficients for the unpolarized gas*. The second row isolates the change in frequency quadrature order. Run `python3 -B analysis/check_finite_part.py ../finite_part_check` in the numerical environment of the archive to repeat both comparisons.

</details>

<details>
<summary>Why the frequency integral preserves the high-density logarithms (Sec. IV and SM Sec. S8)</summary>

Equation (52) is an expansion at fixed $z=\nu/q$. To use it in Eq. (51), let $Q=q_{\rm TF}$ and $X_0=A(z)\log(1/q)+B(z)$. For the unpolarized gas the estimate needed is

```math
\|X(q,qz)-X_0\|_{L^1(dz)}=O(q\log(e/q)).
```

For $0<q<1/2$ write $\mathbf p+\mathbf q/2=t\mathbf n$ with $\mathbf n$ a unit vector and $c=\mathbf n\cdot\hat{\mathbf q}$. The shell in Eq. (9) has the exact parametrization

```math
t=\sqrt{1-q^2(1-c^2)/4}+q|c|u,\qquad -1/2\le u\le 1/2.
```

Use primed variables and $v$ for the second shell. Put $D=|\mathbf n-\mathbf n'|$ and $b_q=q|c|\,|u-v|$. Since $|c-c'|\le D$, the squared distance between the two momenta is $(D^2+b_q^2)[1+O(q)]$. Each radial factor in Eq. (10) equals $f_z(c)=c/(iz-c)$ up to $O(q)\min(1,1/z)$. Integrating the approximate inverse squared distance over the second solid angle gives $\pi\log(1+4/b_q^2)$ for $b_q>0$. The logarithmic singularities in $c$ and $u-v$ are integrable. The error in these replacements thus obeys the stated bound.

Split $f_z(c')$ into $f_z(c)$ and a difference. The diagonal term gives the logarithm and the diagonal part of $B$ in Eq. (S23), since the mean of $-\log|u-v|$ is $3/2$. For the difference, use $|f_z(c')-f_z(c)|\le\min(2,D/z)$ to obtain

```math
\int_0^\infty |f_z(c)[f_z(c')-f_z(c)]|\,dz\le C D\log(2e/D).
```

Setting $b_q=0$ in this term costs at most $C\int_0^2 q^2\log(2e/D)\,dD/(D^2+q^2)=O(q\log(e/q))$. Equation (S22) then gives the rest of $B$. The same bounds give $A,B\in L^1(dz)$.

The shell average of $t^3c^2/(z^2+t^2c^2)$ gives $\mathcal L(q,qz)=h(z)[1+O(q)]$ uniformly. After division of Eq. (51) by $4\pi A_0 Q^2$, the derivative bound $|R'|\le 2/3$ limits the error from replacing $(X,\mathcal L)$ by $(X_0,h)$ to $C\log(e/q)$ per unit $dq$ at small $q$. The difference has a limit at each fixed $q>0$. Dominated convergence and the large-momentum bound in SM Sec. S6 give a constant plus $o(1)$.

For $q<q_0$ with $q_0$ fixed and small, put $x=Q^2h/q^2$ and $\ell=\log(1/Q)$. For each fixed $z$, the small-momentum integral becomes

```math
\frac{h}{2\pi}\int_{Q^2h/q_0^2}^\infty \frac{R(x)-1}{x^2}
\left[A\left(\ell+\tfrac12\log(x/h)\right)+B\right]dx .
```

The term $-2/(3x)$ on $0<x<1$ yields $-a\ell^2/(3\pi)+(J-2b)\ell/(3\pi)$ after frequency integration, up to a constant. The remaining kernel has a finite logarithmic moment and integral $-2/9$ by Eq. (S24). This gives the additional $-a\ell/(9\pi)$ from $q\sim Q$ in Eq. (53). At fixed polarization the same bounds apply in each occupied spin channel with $h$ replaced by $g_\sigma$ as in SM Sec. S8. The constants can depend on polarization.

</details>

## Spin paper (original submission)

The following commands and table refer to the original submission. Run these commands from `ueg-screened-exchange/`. For the December revision, use the archive above.

```bash
python3.12 -m venv .venv && . .venv/bin/activate
python -m pip install -r requirements-spin.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONHASHSEED=0
PYTHONPATH=src python tests/test_all.py     # unit and contract tests
python spin/analytic_audit.py                # exact checks of the analytic results
python validation/analyze_validation.py      # SM S8-S11 summary from the stored replicates
```

The production records were written with Python 3.12.14, NumPy 2.3.5 and SciPy 1.17.0. `production/verify.py` and `production/compute.py` refuse other interpreter versions before writing results. The scripts in `validation/` set the working directory themselves.

### Files for the original submission

| Manuscript item | Code | Data |
|---|---|---|
| Coefficients $A_1,A_2,A_3$, spin moments, Eqs. (31)–(58) | `spin/analytic_audit.py`, `spin/verify_spin_*.py`, `scripts/verify_analytics.py`, `scripts/check_A3_highprec.py` | `spin/generated/` |
| Tables I, III and IV, Figs. 4 and 5, SM Figs. S3–S5 and Table SXX (Estimator A, direct integration) | `production/compute.py`, `production/verify.py`, `production/render.py` | `production/raw/` |
| SM Sec. S15 and Table SXVI, fixed-grid quadrature | `production/compute.py` (fixed grids of SM Sec. S15; data files keep their historical `appendixB` names) | `data/appendixB_grid_*.dat` |
| Fig. 4 radial profile, SM S10 (Estimator B) | `spin/reviewer_numerics.py` | `figs/data/`, `validation/results/axis/` |
| Figs. 2 and 4–6, SM Figs. S2–S5 | `figs/make_*.py` | `figs/data/`, `plot_data/spin/` |
| SM S1–S6 (sampling, errors, external check) | `production/`, `external/`, `pysecdec_check/` (requires pySecDec) | `production/raw/`, `pysecdec_check/recorded_output.txt` |
| SM S7 (third implementation) | `independent_audit/grid/`, `validation/run_s7_converged.py` | `validation/results/s7_converged.json` |
| Table IV column B and SM Sec. S10 (Tables SVIII–SIX): Estimator B interpolation residuals on the converged grid | `validation/run_residual_grid.py`, `run_residual_grid_ext.py`, `analyze_residual_ext.py` | `validation/results/residual_grid_rs10.json`, `residual_grid_ext.json` |
| Sec. V C and SM Sec. S22 (Table SXXI): momentum-cutoff test of the difference from the published values | `validation/run_cutoff_scan.py`, `analyze_cutoff_scan.py` | `validation/results/cutoff_scan.json`, `cutoff_scan_summary.json` |
| SM S8–S11, seed check in Sec. V A | `validation/` | `validation/results/` |
| Fig. 6 and Table II, high-density expansion, Secs. IV and V B, SM Sec. S19 and Tables SXVII–SXIX: $c_{\rm hd}(\zeta)$, $c_1(\zeta)$, direct evaluations at $r_s=10^{-3}$–$10^{-1}$ | `validation/high_density/hd_coefficients.py`, `run_direct_high_density.py`, `fit_high_density.py`, `make_fig_high_density.py` | `validation/high_density/results/` |

Figures 1 and 3 are diagrams drawn in the manuscript source. The figure numbering in `REPRODUCE_SPIN.md` reflects an earlier draft.

## Earlier kernels manuscript (unpublished)

`kernels_checks/`, `kernels_review/` and `plot_data/kernels/` document an earlier manuscript on spectral kernels and Feynman-diagram weights. Some checks also appear in the Mellin-pole paper (SI Sec. S19). The figure and section numbers in this table refer to the earlier manuscript and its Supplementary Material (SM).

| Item | Code | Data |
|---|---|---|
| Constants and coefficients ($e_{2x}$, $A_0$, $D_0$, $c_{\rm hd}$, $A_1$, Mellin and series coefficients) | `src/ueg_exchange/`, `scripts/verify_analytics.py`, `tests/test_all.py` | `data/coefficients.csv`, `data/block_kernel.csv` |
| Supplementary Material Sec. S4 (independent checks, normalization, response asymptotics, Wick counts, chain coefficients, series transfer) | `kernels_checks/run_all.sh` | `kernels_checks/*.json`, `kernels_checks/wick_counts.txt` |
| SM Fig. S1, profile $\Phi(y)$ | `figs/make_phi_fig.py` | `figs/phi_grid_corrected.npy` |
| SM Figs. S2 and S3, $S(\Lambda)$, pole dispersion and $p_{\rm loc}$ | `figs/make_lorentzian_figs.py` | `figs/phi_grid_corrected.npy`, `figs/data/` |
| SM Fig. S4, static kernel $X_c(q)$ | `figs/make_xc_fig.py` | `figs/xc_grid.npy` |
| Grid of $\Phi(y)$ | `scripts/sample_phi_grid.py`, `scripts/recompute_phi_range.py`, `scripts/recompute_phi_fig1_range.py`, `scripts/build_phi_grid_corrected.py`; checks `scripts/phi_point_crosscheck.py`, `scripts/check_phi_panels.py`, `scripts/phi_grid_point_checks.py` | `figs/phi_grid.npy`, `figs/phi_recomputed_*.json`, `figs/phi_fig1_range_recomputed.json`, `figs/phi_grid_point_checks.csv` |
| Grid of $X_c(q)$ | `scripts/sample_xc_grid.py` | `figs/xc_grid.npy` |
| End-to-end reduction and Appendix B checks | `scripts/check_reduction_endtoend.py`, `scripts/check_companion_appendixB.py`, `scripts/check_ring_no_ln2.py` | printed |
| Reviewer verification notebook, Mathematica cross-checks | `kernels_review/` | in the notebook |

Run times on one core: `bash kernels_checks/run_all.sh` about 10 s (it rewrites the stored records byte for byte, apart from `environment.json`, which records the local package versions); the reviewer notebook about 7 min (`python -m pip install -r kernels_review/requirements.txt`, then `python kernels_review/execute_notebook.py kernels_review/kernels_reviewer_verification.ipynb rerun.ipynb`, 388 checks); `scripts/build_phi_grid_corrected.py` a few seconds; the point checks of the $\Phi$ grid several minutes each; the Monte Carlo sampling of the grids hours.

## Mellin-pole paper (v4.21)

Equation, table and section numbers refer to manuscript version v4.21 (main text Eqs. (1)–(59), Supporting Information (SI) Eqs. (S1)–(S104)). `mpp_checks/README.md` lists every reproduced number with its script, and each script stores its checks in `mpp_checks/results/`.

| Manuscript item | Code | Data |
|---|---|---|
| Closed forms and symbolic identities of the main text and SI | `mpp_review/MPP_checks_v4.21.ipynb` (Wolfram Language; `.wls` script version) | `mpp_review/wolfram_check_results_v4.21.json` after execution |
| $d$-dimensional constants and the Lindhard shape $h_d$, $g_2$, $g_3$ (main Sec. 2.2, SI Sec. S1, Table S2) | `mpp_checks/c01_lindhard_d.py` | `mpp_checks/results/` |
| Ring series in $d$ dimensions, $A_d$ and Table 2, comparison with Schlesier et al. (main Sec. 2.8, SI Sec. S2) | `mpp_checks/c02_ring_d.py` | `mpp_checks/results/` |
| First-order exchange polarization in 3D and the Carr–Maradudin coefficient (main Sec. 2.9, SI Sec. S3) | `mpp_checks/c03_response_3d.py` | `mpp_checks/results/` |
| Closed form of $R_2$, its quadrature check and the Ward slopes (main Sec. 3.1, Eq. (58), SI Sec. S4) | `mpp_checks/c04_R2.py` | `mpp_checks/results/` |
| Coefficient $a_{2\ell}$ (main Eqs. (39)–(40), SI Sec. S5) | `mpp_checks/c05_a2l.py` | `mpp_checks/results/` |
| Finite wave number in 2D, SI Table S3 and the static comparison with Das Sarma (SI Sec. S6) | `mpp_checks/c06_finiteq_2d.py`, `mpp_checks/finiteq2d.py`, `mpp_checks/c12_static_dassarma.py`, `mpp_checks/finiteq2d_static*.py` | `mpp_checks/results/` |
| Screened internal exchange line (SI Sec. S7); spin polarization, SI Table S4 (SI Sec. S8) | `mpp_checks/c07_screened_line.py`, `mpp_checks/c08_spin_2d.py` | `mpp_checks/results/` |
| Kite normalization, Lindhard function and Monte Carlo of $\mathcal K[v]$ (SI Sec. S19) | `mpp_checks/c09_kite_3d.py` | `mpp_checks/results/` |
| Frequency integrals, radial reductions, $A_1$ and its cancellation, coupling identities (SI Sec. S19) | `kernels_checks/` (see also the table of the earlier manuscript above) | `kernels_checks/*.json` |
| Direct high-density values of $e_{\rm kite}$ and the fits (main Sec. 3.3, SI Sec. S19, Table S5) | `validation/high_density/run_direct_high_density.py`, `mpp_checks/c10_hd_fit.py` | `validation/high_density/results/`, `mpp_checks/results/` |
| Low-density term $A_1/q_*$, Table 3, direct values at $r_s=10^8$, $2\times10^5$, $10^6$ and the momentum-cutoff comparison with BRM (main Sec. 3.3) | `mpp_checks/c11_lowdensity_kite.py`, `production/`, `validation/run_cutoff_scan.py` | `production/raw/tableI/`, `production/reference_brm.json`, `validation/results/cutoff_scan_summary.json` |
| Data behind main Figs. 1, 2 and 4 | `mpp_checks/fig_data.py` | `mpp_checks/figure_data/` |
| Main Figs. 1–4 (Figs. 1, 2, 4 matplotlib, Fig. 3 TikZ) | `mpp_figures/make_figures.py` | `mpp_figures/fig*.pdf` |

Run times on one core: `python mpp_checks/run_all.py` about 1.5 h (`--quick` about 3 min); the Wolfram notebook a few minutes.

The directories `plot_data/spin/` and `plot_data/kernels/` contain plot data for the original spin submission and the earlier kernels manuscript, respectively.

## Integrity

The SHA-256 digest of `data/BX14974_numerical_data.tar.gz` is

```text
2cbe09a2bb65398cd1f4f19ba552f7ec570dff3d2e802c8b9804cba55ff5d0cb
```

The archive has its own checksums. After restoration, the SHA-256 digest of `BX14974_full/SHA256SUMS` is `0b08a4dc1947bdff9eae69aba12cfc6e86e469c1228761d8ebf745b192b8894f`. The restoration script checks this digest automatically.

The older `release_manifest.json` omits the revised archive and lists files absent from this checkout. Its repository-wide check cannot verify this distribution. Use the archive digest and the checks in `restore.py` for the revised spin paper.

## Layout

```
src/ueg_exchange/    core library (Lindhard function, kernels, constants)
production/          Estimator A (direct integration), verification, raw records
external/            integrand of the representation used by production/
spin/                spin-paper analytic checks and Estimator B (imaginary-axis quadrature)
independent_audit/   third, separately written implementation (original spin SM S7)
validation/          spin-dependent and convergence checks (original spin SM S7-S11)
scripts/             analytic checks, grid generation for Phi and X_c, diagnostics
figs/, plot_data/    figure scripts and plot data for earlier calculations
kernels_checks/      checks written for the earlier kernels manuscript, partly used by the Mellin-pole paper
kernels_review/      reviewer notebook and Mathematica checks of the earlier kernels manuscript
mpp_checks/          Mellin-pole paper: numerical checks, figure data
mpp_review/          Mellin-pole paper: Wolfram Language notebook of the closed forms
mpp_figures/         Mellin-pole paper: scripts of the main-text figures and the PDF files
pysecdec_check/      external check of two coefficient integrals
tests/               unit and contract tests
data/                input and reference tables, and the archive of the revised spin paper
```
