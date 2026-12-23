# What is a noisy quantum memory worth in ordinary bits?

**Paper title:** How much classical memory is a noisy quantum memory worth?

23 December 2026 · Theory paper

A quantum reservoir computer feeds a data stream into a few qubits and trains only a readout. Its power is often attributed to the $2^n$ levels of $n$ qubits. This paper asks what that memory is worth in ordinary bits, and on which tasks the worth can be seen.

**A memory of $n$ qubits that is driven by random gates and loses a fraction $\varepsilon$ of its signal per step is worth $(2^n-1)\log_2(1/\varepsilon)$ classical bits, up to about one bit.** Two qubits that lose 0.1% per step are worth about 30 bits, and ten qubits about 10,200 bits. A classical machine pays this price again at every step, whatever rule it uses.

**On benchmarks with independent random inputs the picture is the opposite.** Tasks such as delayed recall, parity and NARMA-10 cannot show an exponential memory saving at fixed error with readout weights of moderate size, unless the reservoir remembers for exponentially many steps.

The advantage is in memory, not in speed, and the tasks that show it are artificial. A few bytes of ordinary memory solve the two-qubit example below.

[21-page paper with supplement (PDF)](paper.pdf) · [LaTeX source](paper.tex) · [Checks](checks/) · [What else was tried](RESEARCH_LOG.md) · [Cite](#cite-this-paper)

> **Status: finished, not reviewed.** This study will not be developed further. Claude (Anthropic) developed and checked the proofs. No human expert has verified them. A reader who wants to check one thing should start with Theorem 4, because the classical limits in Theorems 1 and 8 depend on it.

## Results

| Result | Statement | Relation to earlier work |
| --- | --- | --- |
| The law (Theorems 1 and 2, Corollary 3) | The smallest number $K$ of classical states that keeps up satisfies $\tfrac2e\varepsilon^{-(2^n-1)}\le K\le\lceil 2\varepsilon^{-(2^n-1)}\rceil$. | Known for a single use of the memory ([Svegborn, Bernal and Tavakoli](https://arxiv.org/abs/2611.26126)); repeated use not found |
| Tail inequality (Theorem 4) | Among traceless matrices of norm 1, pure states give the overlap $\mathrm{tr}(xwyw^\dagger)$ with a random unitary $w$ its heaviest upper tail. | Not found |
| Small loss (Theorem 5) | For small enough $\varepsilon$ the lower bound improves to $\varepsilon^{-(2^n-1)}$. How small is proved only for one qubit. | Not found for repeated use |
| Two fixed gates (Theorem 7) | One qubit driven by one explicit pair of gates needs at least $0.0277/\ln\frac{1}{1-\varepsilon}$ classical states. | Uses the known spectrum of this pair ([Parzanchevski and Sarnak](https://arxiv.org/abs/1704.02106)) |
| Trained reservoir (Theorems 8 and 9) | Two noisy qubits and a small learner use 8.9 bits in total. Every classical learner needs at least 26.9 bits to match their score, however long it trains. | Ingredients known; combination not found |
| Benchmarks (Theorem 10, Corollary 11) | With independent inputs, an exponential memory saving needs a memory time that is itself exponential in $n$. | Adapts [online learning of quantum states](https://arxiv.org/abs/1802.09025) |
| Recall and parity (Theorem 12) | One qubit in one copy is worth at most $2\ln2\approx1.39$ classical bits. | Uses Holevo's bound |
| Conserved charge (Theorems S11 to S13) | Reservoirs that conserve a charge forget like $j^{-3/2}$ instead of exponentially, proved for $j\le n/2-1$ steps. With fresh random gates their total memory is at most 13/2 for every $n$. | Not found; no quantum advantage |

"Not found" means that a limited literature search did not turn it up. The search on benchmarks was shorter than the one on the memory law.

## Limits

- **Random gates.** The main law assumes a new, fully random $n$-qubit gate in every step. Real reservoirs repeat a few gates, and for those there is only the one-qubit result.
- **Register loss.** $\varepsilon$ is the loss of the whole register per step. It grows with $n$ on hardware, so the large values do not describe present machines without error correction.
- **Computing time.** The classical machine for the benchmarks needs little memory but works with $2^n$-dimensional matrices. A quantum reservoir could still be faster.
- **Standard tasks.** On NARMA-10 the simulated six-qubit reservoirs explained 0.67 of the variance on average. The best of 40 simple classical machines with six bits explained 0.71.

## Open questions

1. Can a reservoir with an exponentially long memory time save exponentially much memory on a task with independent random inputs? The paper conjectures that it cannot. A counterexample would be a large quantum memory advantage on a simple task.
2. Does the main law hold for a few fixed gates on two or more qubits?
3. Up to which $\varepsilon$ does Theorem 5 hold for two or more qubits? Exact calculations suggest about 0.6.

## Reproduce the checks

The proofs do not rely on simulations. Theorem 7 uses one integral evaluated in floating point. The checks below test the statements and recompute the numbers in the tables. Run them from `checks/`. They were run with Python 3.9, NumPy 1.26 and SciPy 1.13; only `fixed_gates.py` needs SciPy. Stored outputs are in [`checks/outputs/`](checks/outputs/).

| Item | Command |
| --- | --- |
| Tables 1 and 2 | `python3 paper_numbers.py` |
| Table 3 | `python3 running_size.py` |
| Theorem 4 in exact arithmetic | `python3 tail_exact.py N seconds seed`, for $N=2,\dots,5$ |
| Lemma S1, lattice-point counts | `python3 polytope_check.py` |
| Lemma S4, search for better machines (Table S1) | `python3 step_attack.py N K` |
| Proposition S5 | `python3 crossing_exact.py N seconds seed`, `python3 crossing_local.py N seconds seed`, `python3 crossing_identity.py` |
| Theorem 7 | `python3 fixed_gates.py` |
| Theorem 9, gate by gate | `python3 learner_sim.py 2 100 0.01 29 475 20 20000 1` |
| Theorem 9, thousands of learners | `python3 learner_fast.py 1 100 0.01 14 115 8000 1000000 1`, then `2 100 0.01 29 475 4000 1000000 2` and `3 100 0.01 47 1261 1500 1000000 3` |
| Theorem 10 (Table S2) | `python3 running_check.py 1 0 10 3 1000 6 24 10 1`, then `2 0 10 3 1500 6 24 8 2`, `1 0.15 10 3 800 6 24 4 3` and `2 0.15 10 3 1200 6 24 2 4` |
| Theorem 12 on small random reservoirs | `python3 recall_check.py` |
| Proposition S9 | `python3 chaotic_window.py qubits draws`, with `2 300`, `3 200`, `4 120`, `5 60` and `6 24` |
| Theorem S11 | `python3 catalan_check.py` |
| Theorem S12 | `python3 ceiling_small.py n 1 6 3 3` for $n=2,\dots,5$; `python3 ceiling_large.py n 1 6 3 3` for $n=8,12,16$ |
| Theorem S13 (Table S3) | `python3 charge_circuits.py seed interaction dephasing`, `python3 charge_classical.py chain 0` (also `chain 1`, `star 0`, `star 1`), then `python3 charge_summary.py` |
| Second check of selected numbers | `python3 spot_checks.py` |

The scripts that take a number of seconds cover as many cases as fit into that time, so their counts depend on the computer. The sample sizes and seeds of the four stored `learner_sim.py` runs were not recorded; the command above is an example of the same test.

## Related papers in this collection

- [The price of forgetting](https://github.com/eybmits/research-marginalia/releases/tag/price-of-forgetting-v1.0) bounds the memory of a reservoir by its forgetting time. It also gives a designed reservoir with an exponential memory advantage that forgets only after exponentially many steps. Its inputs are not independent, so it does not answer open question 1.
- [How many classical bits does a 12-qubit cross-entropy score require?](../../quantum-information-and-algorithms/clifford-cross-entropy/) treats a state that is stored once and measured.

## How this paper was made

The study was carried out with Claude (Anthropic), an AI system, in sessions directed by Markus Baumann. Claude developed the results, proofs, code and text, and also checked the proofs. Corrections are welcome as issues or pull requests.

## Cite this paper

Markus Baumann. *How much classical memory is a noisy quantum memory worth?* Research Marginalia, version 1.0, 23 December 2026. [Release noisy-quantum-memory-v1.0](https://github.com/eybmits/research-marginalia/releases/tag/noisy-quantum-memory-v1.0)

```bibtex
@misc{baumann2026noisyquantummemory,
  author       = {Baumann, Markus},
  title        = {{How much classical memory is a noisy quantum memory worth?}},
  year         = {2026},
  month        = dec,
  howpublished = {Research Marginalia, GitHub},
  url          = {https://github.com/eybmits/research-marginalia/releases/tag/noisy-quantum-memory-v1.0},
  note         = {Version 1.0, 23 December 2026. Not peer reviewed}
}
```

The release keeps this version and its PDF fixed. The entry is also in [CITATION.bib](CITATION.bib).

[← Paper catalog](../../)
