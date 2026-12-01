# Unbounded Linear Onset Escape in a Dynamically Screened Full-Band Eliashberg Model with Fast Phonon Modes

Davis Rens ([`davrens101`](https://github.com/davrens101)) · SuperMatics Inc. · [ORCID 0000-0001-5839-5197](https://orcid.org/0000-0001-5839-5197)

The paper asks whether the bounded-gap linearized pairing onset can remain uniformly bounded when a positive phonon frequency grows while coupling strengths, band parameters, and plasma parameters stay fixed. For the exact full-band model with dynamic Coulomb screening, it proves no uniform upper bound across three specified phonon-spectrum families, while each fixed spectrum covered has a finite high-temperature ceiling. The result follows on the free-initialized normal branch and is a mathematical model result, not a material prediction or measurement.

![Proof mechanism: the normal-state estimate, pairing test, and continuity argument.](paper/figures/escape-schematic.png)

| Result | Conditions and scope | Status |
| --- | --- | --- |
| Single positive mode | Fixed strength; frequency $e j^3$; onset exceeds $e j^4$ for sufficiently large $j$. | proved |
| Co-scaled signed pair | Strengths $1,-1/8$ and frequencies $e j^3,2e j^3$; same lower bound for sufficiently large $j$. | proved |
| Moving positive plus fixed negative modes | Positive net strength; frequency $E_*j^3$; onset exceeds $E_*j^4$ for sufficiently large $j$. | proved |
| Each covered fixed spectrum | Has a finite high-temperature ceiling. | proved |
| Nonpositive net strength, general signed spectra | Not classified by these results. | open |

- Preprint: <https://doi.org/10.5281/zenodo.24694271>
- Software supplement: <https://doi.org/10.5281/zenodo.24694285>
- Research page: <https://supermatics.io/research/dynamically-screened-onset-escape>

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
