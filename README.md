# Unbounded Linear Onset Escape in a Dynamically Screened Full-Band Eliashberg Model with Fast Phonon Modes

Davis Rens ([`davrens101`](https://github.com/davrens101)) · SuperMatics Inc. · [ORCID 0000-0001-5839-5197](https://orcid.org/0000-0001-5839-5197)

The paper asks whether the bounded-gap linearized pairing onset can remain uniformly bounded when a positive phonon frequency grows while coupling strengths, band parameters, and plasma parameters stay fixed. For the exact full-band model with dynamic Coulomb screening, it proves no uniform upper bound across three specified phonon-spectrum families, while each fixed spectrum covered has a finite high-temperature ceiling. The result follows on the free-initialized normal branch and is a mathematical model result, not a material prediction or measurement.

![Proof mechanism: the normal-state estimate, pairing test, and continuity argument.](paper/figures/escape-schematic.png)

For the three escape results, Assumptions A1--A4 fix the positive finite band and plasma parameters, use the free-initialized $N_1$ branch from $Z^{(0)}\equiv1$, require a bounded-gap solution in $X$, and restrict spectra to finite energy-independent mode lists. Exact definitions and every row-specific hypothesis appear in Section 3, Table 2, and the cited theorem statements.

| Result | Conditions and scope | Status |
| --- | --- | --- |
| Single positive mode | A1--A4; fixed $\Lambda>0$ and arbitrary $e>0$; every integer $j\ge1$; $\mathcal{P}=\{(\Lambda,e j^3)\}$, $\mathcal{N}=\emptyset$. Each fixed $j$ has a finite ceiling; onset exceeds $e j^4$ only for sufficiently large $j$. Full hypotheses: paper Table 2 / Theorem 1. | proved |
| Co-scaled signed pair | A1--A4; fixed $e>0$ and integer $j\ge2$; positive mode $(1,e j^3)$ and negative mode $(1/8,2e j^3)$. Margins fixed at $S=7/8$, $\Lambda_++\Lambda_-=9/8$, $\kappa=1/4$, $\eta=1/2$; each fixed $j$ has a finite ceiling, and onset exceeds $e j^4$ for sufficiently large $j$. Full hypotheses: paper Table 2 / Theorem 2. | proved |
| Moving positive plus fixed negative modes | A1--A4; $\lambda>0$, $E_*>0$, integer $j\ge1$, and a nonempty finite fixed list with $\nu_r>0$, $\Xi_r>0$ for $r=1,\ldots,R$; $S=\lambda-\sum_r\nu_r>0$, with moving frequency $E_*j^3$. Uniform transfer dominance fails ($\eta\to-\infty$); sufficiently large $j$ have a finite ceiling and onset exceeds $E_*j^4$. Full hypotheses: paper Table 2 / Theorem 3. | proved |
| High-temperature ceiling | For $T_{\mathrm{env}}\ge\max(\Omega_{\mathrm{env}},E_p,4ak_F^2/\pi)$, the envelope and odd-floor conditions hold for all $t\ge T_{\mathrm{env}}$ with fixed $\Lambda_{\mathrm{env}},\Omega_{\mathrm{env}},\delta>0$, and $|F_l(t)|\le\Lambda_{\mathrm{env}}f_{\Omega_{\mathrm{env}}}(l;t)$ for every integer $l\ge1$. If these conditions hold for all sufficiently large $t$, then $k_B T_{\mathrm{lin}}\le t_0<\infty$. Full hypotheses: paper Table 2 / Theorem 4. | proved |
| Nonpositive net strength, general signed spectra | Not classified by these results. | open |

- Preprint: <https://doi.org/10.5281/zenodo.24694271>
- Software supplement: <https://doi.org/10.5281/zenodo.24694285>
- Research page: <https://supermatics.io/research/dynamically-screened-onset-escape>
- Local PDF artifact: `paper/main.pdf` (24 pages; 282,877 bytes; SHA-256 `b92043de148c2bfa040ee9fec4c25d1fc03d43a659dc7dcf0f79da1f2f8d4217`).

The paper proves that the bounded-gap linearized onset has no uniform upper bound across three specified phonon-spectrum families at fixed band and plasma parameters: a single fast positive mode, a co-scaled signed pair under uniform dominance, and a growing positive mode with fixed-frequency negative modes of smaller total strength. Each fixed spectrum covered by the escape results has a finite high-temperature ceiling. These are mathematical model results, not material predictions or measurements. Unlike [the spectral-limit preprint](https://doi.org/10.5281/zenodo.24694259), this work varies the phonons, not the band parameter.

## Replay

Use Python 3.12.11 and a POSIX shell (`sh`) with `sha256sum` and `mktemp` on `PATH`. Git Bash supplies both on Windows. On macOS, use `sha256sum` from GNU coreutils (for example, put `$(brew --prefix coreutils)/libexec/gnubin` on `PATH` if using Homebrew) and the system `mktemp`. Install the two pinned Python packages and run:

```sh
python -m pip install -r replay/requirements.txt
sh replay/run.sh
```

Set `PYTHON` to an interpreter path if it is not `python`. No input files, native solver, or network access are needed to run the replays after installation. `run.sh` sets BLAS thread counts to one, prints SHA-256 digests for each replay dependency file, and checks both the exit status and intended diagnostic in each separate process. `replay/RECEIPT.txt` captures the reference execution: three baseline exits of 0 and 28 deliberately failing controls (exit 1).

| Script | Scope |
| --- | --- |
| `replay/DynJ14/replay.py` | NumPy float64 single-mode sentinels and a 256-frequency comparator with energy-independent normal widths and no normal Coulomb term. |
| `replay/DynJ15/replay.py` | 70-decimal-digit mpmath sentinels for the co-scaled signed pair. |
| `replay/DynJ16/replay.py` | 70-decimal-digit mpmath sentinels for one growing positive mode and one fixed-frequency negative mode with positive net strength. |

None of these scripts computes the energy-dependent continuum normal branch, estimates the true onset, or proves any theorem. The continuum arguments are in the [preprint](https://doi.org/10.5281/zenodo.24694271); the GitHub repository also contains the source at `paper/main.tex`.

## License

The paper, including its source and PDF in the GitHub repository, is licensed [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The Zenodo software archive contains only the replay and supporting software documentation under [Apache-2.0](LICENSE), not the paper or its source.
