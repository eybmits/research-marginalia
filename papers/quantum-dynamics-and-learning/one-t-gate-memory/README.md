# A small extra gate can make quantum memory hard to replace

**Paper title:** One T gate per step makes a quantum memory exponentially costly to replace

23 December 2026 · Theory paper

A quantum system driven by a time series keeps a record of its inputs. How much classical memory would it take to replace that record? This paper asks the question for a circuit that is drawn once and then repeated at every step: an $n$-qubit Clifford circuit, followed by a fixed Pauli kick whenever the input bit is 1. To replace the device means to store its final state so well that it can be recreated with a fixed mean fidelity $F$.

**Without a T gate, $n$ classical bits and a step counter replace the device exactly, however long the series. With one T gate per step, almost every such circuit eventually needs about $2^n\log_2\frac{1}{1-F}$ bits, to leading order as many as random quantum states.** For 60 qubits and $F=\frac12$ this is about $10^{18}$ bits instead of 60, for more than 99% of the circuits. The bound holds for classical machines with unlimited computing power that know the circuit and read the whole series before they store anything.

The cost is proven only for very long series. The series must be at least as long as the number of bits it costs, so exponentially long, and the paper gives no bound on when the cost appears. The result compares memories. It is not a useful quantum advantage and not a proposal for an experiment.

[24-page paper: Letter and Supplemental Material (PDF)](paper.pdf) · [LaTeX source of the Letter](paper.tex) · [LaTeX source of the supplement](supplement.tex) · [Bibliography](refs.bib) · [Checks, simulations and data](checks/) · [What else was tried](RESEARCH_LOG.md) · [Cite](#cite-this-paper)

> **Status: finished, not peer reviewed.** This study will not be developed further. Claude (Anthropic) developed and checked the proofs. No human expert has verified them. A reader who wants to check one thing should start with Theorem 1 (proof on [p. 7](paper.pdf#page=7)), because the memory cost in Theorem 3 depends on it.

## Results

| Result | Statement | Proof |
| --- | --- | --- |
| Cheap or continuous (Theorem 1) | For every Clifford circuit there are two cases. Either $2n+n(n+1)/2$ bits and a step counter replace the device forever, or its steps can approximate the T gate, the Clifford circuit and all rotations about the axis of the T gate. | [p. 7](paper.pdf#page=7) |
| Spectators (Theorem 2) | In a random circuit exactly $j$ qubits take no part in the rotations with probability $2^{-(j+1)}/(1-4^{-n})$. | [p. 10](paper.pdf#page=10) |
| Memory cost (Theorem 3) | For all but a fraction $O(n^2 2^{-n})$ of the circuits and long enough series, a memory with mean fidelity $F$ needs $2^n\log_2\frac{1}{1-F}-O(4^j+n)$ bits. For any distribution of states, $2^n\log_2\frac{1}{1-F}+O(\log n)$ bits are enough. | [p. 11](paper.pdf#page=11) |
| Linear growth | If the steps generate all unitaries, which held for about one in six sampled circuits, the cost grows at least linearly after an initial time, as long as $\gamma L\le 2^{n/2}$ for a series of length $L$. The rate $\gamma$ is positive, but no lower bound on it is known. | [p. 18](paper.pdf#page=18) |
| Random unitary (Theorem 4) | If one Haar-random unitary is repeated instead, every input bit costs one classical bit up to series of about $2^{n/3}/23$ steps. For 60 qubits, 45,420 input bits need more than 45,418 classical bits. | [p. 20](paper.pdf#page=20) |

"Continuous" does not mean "expensive". Some free-fermion circuits fall into the continuous case of Theorem 1 and still need only polynomially many bits. Theorem 3 shows that such circuits are rare.

In exact simulations of 8 qubits and 14 steps, all six sampled circuits with a T gate need at least 8.5 to 9.4 bits for $F=\frac12$, and the best memories found have 11 or 12 bits. Without a T gate, 7 bits are enough.

## What is new, and what is not

That general $n$-qubit states cost of order $2^n$ classical bits is known. Kretschmer and colleagues discuss the test with one measurement per series as a variant of their experiment, and prove a bound of the same form for random states. The proofs use known classifications of the groups that Pauli rotations generate, and a known spectral-gap theorem. [Montanaro](https://doi.org/10.22331/q-2019-06-28-154) · [Kretschmer et al.](https://arxiv.org/abs/2509.07255) · [McLaughlin](https://doi.org/10.1215/ijm/1256053741) · [Aguilar et al.](https://arxiv.org/abs/2408.00081) · [Cuypers](https://arxiv.org/abs/2603.08373) · [Benoist and de Saxcé](https://doi.org/10.1007/s00222-015-0636-2)

Short literature searches did not find Theorem 1 for a fixed circuit with one kick, the distribution of spectators in Theorem 2, or the memory cost in Theorem 3. They were not exhaustive.

## Limits and open problems

- **How fast does the cost grow?** This is the main open problem. If the rate $\gamma$ falls no faster than a power of $1/n$, polynomially many steps are enough to exceed any fixed power of $n$.
- **Typical means deep.** The result covers typical elements of the Clifford group. It does not cover shallow or local circuits.
- **Easier questions cost less.** The question comes after the series and at random. A reservoir computer with fixed observables and a trained readout may need far less memory.
- **No errors allowed.** An exponential cost needs an exponentially small error rate per step.
- **Hard to observe.** Single forecast averages have size $2^{-n}$ and take about $2^n$ runs to resolve. The test with one measurement per series avoids this, but its random basis needs exponentially many gates.

## Reproduce the results

Run the commands from `checks/`. They were run with Python 3.14, NumPy 2.4 and Matplotlib 3.11; only `figures.py` needs Matplotlib. `check_symmetries.py` uses SciPy in one rare case. Outputs are stored in [`checks/outputs/`](checks/outputs/) and the data behind the figures in [`checks/records/`](checks/records/).

```sh
# Checks of the proofs
python3 check_proof_steps.py 2 400 1     # Theorem S2(c): the group elements of steps 1 to 5 as explicit matrices; also 3 400 1, 4 150 1, 5 60 1, 6 20 1
python3 check_cheap_case.py 2 40 1 40    # Theorem S2(b): number of distinct states in the cheap case; also 3 25 1 30
python3 check_symmetries.py 3 150 1      # symmetries of the exact circuit against the prediction over F2; also 2 200 1, 4 12 1
python3 check_free_fermions.py           # the free-fermion example after Theorem S2
python3 check_spectators.py 60 300 1     # Theorem S3 and the frequencies of the group types; also 2 40000 1, 4 20000 1, 8 12000 1, 16 6000 1, 20 3000 1
python3 check_class_count.py             # the count used in Lemma S4
python3 check_sectors.py 5 400 1         # Lemmas S5 and S7; also 4 1500 1 and n 3000 1 for n = 6, 8, 10, 14
python3 check_frames.py                  # second moments in Lemma S8, and the numbers for 60 qubits
python3 check_longtime.py 5 4 1          # Lemma S8 against simulated long series; also 5 4 2, 4 5 1
python3 check_bounds.py                  # Lemma S9 against optimized memories, and the upper bound

# Figures and rates, from the saved records
python3 figures.py                       # Figures 2 and 3
python3 fit_decay.py                     # decay rates in the section on linear growth

# Recompute the records
python3 data_spectators.py 60 2000 1     # Figure 2(b); also with 2 and 3 as the last number
python3 data_moment.py 10 T 4            # Figure 3(a); also 10 clifford 3, 10 haar 2, and 6 T 6, 8 T 6 for the decay rates
python3 data_two_sided.py 8 T 0 14       # Figure 3(b); also T 1 to 5, clifford 0 to 3, haar 0 and 1
```

All runs are seeded. Before publication, all checks and 11 of the 20 records were recomputed from this folder; the 11 records came out identical. The other nine, all for Figure 3(b), were not recomputed. Most take seconds to a few minutes on one core. `data_moment.py` with 10 qubits and `data_two_sided.py` take about ten minutes each.

`f2.py` holds the linear algebra over the two-element field, and `circuits.py` builds the random circuits. To rebuild the PDF, run `sh build.sh` in this directory. It needs a TeX distribution with REVTeX 4.2, Ghostscript and `pdfinfo`.

## Related papers in this collection

- [How much classical memory is a noisy quantum memory worth?](../noisy-quantum-memory/) treats memories that are driven by a new random gate in every step and lose part of their signal. The device here repeats one circuit and has no loss.
- [The price of forgetting](https://github.com/eybmits/research-marginalia/releases/tag/price-of-forgetting-v1.0) bounds the memory of reservoirs that forget their initial state. The device here is closed and never forgets.

## How this paper was made

The paper was developed with Claude (Anthropic), an AI system, in sessions directed by Markus Baumann. Claude developed the proofs, the code and the text, and separate AI reviewers tried to break them. The [research log](RESEARCH_LOG.md) lists earlier versions, errors found and fixed, and what was not checked. Corrections are welcome as issues.

## Cite this paper

Markus Baumann. *One T gate per step makes a quantum memory exponentially costly to replace*. Research Marginalia, version 1.0, 23 December 2026. [Release one-t-gate-memory-v1.0](https://github.com/eybmits/research-marginalia/releases/tag/one-t-gate-memory-v1.0)

```bibtex
@misc{baumann2026onetgatememory,
  author       = {Baumann, Markus},
  title        = {{One T gate per step makes a quantum memory exponentially costly to replace}},
  year         = {2026},
  month        = dec,
  howpublished = {Research Marginalia, GitHub},
  url          = {https://github.com/eybmits/research-marginalia/releases/tag/one-t-gate-memory-v1.0},
  note         = {Version 1.0, 23 December 2026. Not peer reviewed}
}
```

The release keeps this version and its PDF fixed. The entry is also in [CITATION.bib](CITATION.bib).

[← Paper catalog](../../)
