# Making errors in a quantum memory cancel each other out

**Paper title:** Exponential suppression of logical errors by changing surface-code stabilizer signs

23 December 2026 · Theory paper

A surface code stores one qubit in many. While it waits, small unwanted rotations and crosstalk between neighbouring qubits act on it. These errors are coherent: their amplitudes add up, and measuring the checks can then reveal information about the stored qubit that no later correction restores.

**A fixed pattern of $X$ gates before and after the waiting time makes most of these amplitudes cancel.** In the model studied here, every crosstalk term inside the code disappears and only two chains on the boundary remain. The paper gives a proof that the gain grows exponentially with the code distance, even when the ordinary code is allowed the best possible quantum recovery. At distance seven the logical error is **85 times smaller**.

The result holds for one waiting interval with ideal checks. It has not been tested on hardware.

[13-page paper (PDF)](paper.pdf) · [LaTeX source](paper.tex) · [Checks](checks/) · [Cite](#cite-this-paper)

> **Status: finished, not reviewed.** This study will not be developed further. The proofs, code and text were developed with AI assistance. No human expert has verified the proofs.

## Results

Angles are 0.028 rad for the single-qubit rotation and 0.040 rad for the crosstalk. The table gives the entanglement infidelity, computed over all check outcomes.

| Code distance | Ordinary code, best quantum recovery | With the pattern, Pauli recovery | Reduction |
| ---: | ---: | ---: | ---: |
| 3 | 7.656 × 10⁻³ | 1.566 × 10⁻³ | 4.89 |
| 5 | 5.079 × 10⁻⁴ | 1.257 × 10⁻⁵ | 40.39 |
| 7 | 6.436 × 10⁻⁴ | 7.531 × 10⁻⁶ | **85.46** |

- **Exponential gain (Theorem 1).** At these angles the ratio grows at least like $1.22^{(d-1)/4}$ times a constant. The proven constants are small: for distances $4k-1$ the theorem guarantees a gain only from $k=17$, that is distance 67. The table is a separate calculation.
- **Unknown angles.** At distance seven, with every angle varying by up to 25% and unknown to the decoder, the error is 8.68 × 10⁻⁶ with the pattern and 8.40 × 10⁻⁴ without it. Here both codes use Pauli recovery.
- **A proposed experiment.** Six circuits on nine qubits would test the effect at distance three. In simulations with 1% readout error, 99.1% of the trials confirm it. At 1.5% none do.

## Limits

- **One interval, ideal checks.** The paper makes no claim about repeated noisy check measurements, faults that change the check signs during the wait, or memories dominated by random errors.
- **Both error types are needed.** At odd distance the ordinary code can correct pure crosstalk exactly, and pure single-qubit rotations exactly if any quantum recovery is allowed. The gain in the table comes from the two acting together.
- **Not always the best pattern.** At distance five and the angles above, 2 of the 4,096 possible sign choices are slightly better.
- **No computational advantage.** The code with the pattern can be simulated efficiently on a classical computer.

## Earlier work

Choosing check signs, or equivalently applying Pauli gates around the noise, to make coherent errors cancel is a known idea: see [Cai, Xu and Benjamin](https://arxiv.org/abs/1906.06270), [Hu and colleagues](https://arxiv.org/abs/2011.00197), [Debroy and colleagues](https://arxiv.org/abs/2105.05068) and [Rajmohan and colleagues](https://arxiv.org/abs/2607.22503). [Darmawan, Kolesnyk and König](https://arxiv.org/abs/2609.40279) analysed crosstalk in surface codes. This study gives a pattern for crosstalk combined with single-qubit rotations and compares the exponential rates. A brief literature search did not find that specific result, which does not establish priority.

## Reproduce the checks

Run the commands from `checks/`. They need Python 3 with NumPy and SciPy and a C++17 compiler. Stored outputs are in [`checks/results/`](checks/results/).

```sh
mkdir -p build
for p in quantum walsh blind full; do c++ -O3 -std=c++17 sim/$p.cpp -o build/$p; done
```

| Item | Command | Stored output |
| --- | --- | --- |
| Theorem 1, exact certificate (Table 3) | `python3 -B sim/certify.py` | `certificate.txt` |
| Transfer matrix | `python3 -B sim/transfer.py` | `transfer.txt` |
| Strip quantities at distances 11 to 29 | `python3 -B sim/verify_transfer.py` | `strip_checks.txt` |
| Table 1 and Figure 3a | `python3 -B sim/q_grid.py \| build/quantum` | `qoptimal.csv` |
| Figure 3b | `python3 -B sim/robust_grid.py spread \| build/walsh` | `walsh_spread.csv` |
| Unknown angles | `python3 -B sim/blind_grid.py \| build/blind` | `blind.csv` |
| Second calculation of the Pauli risks at distance seven | `python3 -B sim/instances.py 7,.35,.04 \| build/full raw merged root`, and the same with `sim/protected.py` | `angle7.csv`, `protected.csv` |
| All 4,096 sign choices at distance five | `python3 -B sim/sector_scan.py` (overwrites the stored file) | `sectors.csv` |
| Weak-angle coefficients | `python3 -B sim/optimality.py` | `coefficients.txt` |
| Edge counts and small distances | `python3 -B sim/protected.py` | `protected_check.txt` |
| Nine-qubit circuits | `python3 -B experiment/nine.py`, then with `--counts experiment/synthetic_counts.json` | `nine.txt` |
| Table 2 | `python3 -B experiment/nine.py --power build/nine_power.csv` | `nine_power.csv` |
| Figure 3 plot (needs Matplotlib) | `python3 -B sim/figures.py` | `../figures/performance.pdf` |

The full runs at distance seven need a lot of memory. The last digits of some outputs depend on the computer. The counts in [`checks/experiment/`](checks/experiment/) are synthetic, and the six circuits are supplied as OpenQASM files.

Before publication, the certificate, the transfer matrix, the strip comparison, the coefficients, all of Table 1 and the quoted unknown-angle numbers were recomputed and agree with the stored results. The full scan of 4,096 sign choices and the whole of Figure 3b were not rerun.

## How this paper was made

The first draft, dated 21 December 2026, was developed with OpenAI Codex in sessions directed by Markus Baumann. Claude (Anthropic) then checked the proofs, numbers and references. This led to a corrected edge count, a clearer account of earlier work and a narrower statement on which patterns are optimal. The main theorem and the numbers in the table did not change. Corrections are welcome as issues or pull requests.

## Cite this paper

Markus Baumann. *Exponential suppression of logical errors by changing surface-code stabilizer signs*. Research Marginalia, version 1.0, 23 December 2026. [Release surface-code-signs-v1.0](https://github.com/eybmits/research-marginalia/releases/tag/surface-code-signs-v1.0)

```bibtex
@misc{baumann2026surfacecodesigns,
  author       = {Baumann, Markus},
  title        = {{Exponential suppression of logical errors by changing surface-code stabilizer signs}},
  year         = {2026},
  month        = dec,
  howpublished = {Research Marginalia, GitHub},
  url          = {https://github.com/eybmits/research-marginalia/releases/tag/surface-code-signs-v1.0},
  note         = {Version 1.0, 23 December 2026. Not peer reviewed}
}
```

The release keeps this version and its PDF fixed. The entry is also in [CITATION.bib](CITATION.bib).

[← Paper catalog](../../)
