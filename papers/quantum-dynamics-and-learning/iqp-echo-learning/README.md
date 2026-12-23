# Undo a quantum computation to reveal its noise

**Paper title:** Learning a noisy quantum circuit by reversing pulse signs

23 December 2026 · Theory paper

A noisy quantum processor produces output that looks almost like coin flips. To predict what a long run will look like, one has to know the error rate, and the ordinary output reveals it only slowly. This paper studies a simple alternative: split every gate into two pulses and reverse the second one. The gates then cancel, the errors do not, and the remaining bit flips can be counted.

**For random circuits of commuting phase gates (IQP circuits) with one unknown error rate, the reversed run needs a number of shots that grows only like $\log m$ with the qubit number $m$. Every method that uses only ordinary output needs polynomially many**, even with unlimited computing time. Here the noise is at the level where a batch of $k$ shots, polynomial in $m$, just reveals the circuit.

Once the rate is known, a generator imitates the noisy device by mixing a few ideal quantum samples into fair coin flips. Classical models of low order cannot do the same. For arbitrary classical algorithms this holds only under an unproven conjecture.

[14-page paper (PDF)](paper.pdf) · [LaTeX source](paper.tex) · [Checks](checks/) · [Cite](#cite-this-paper)

> **Status: finished, not reviewed.** This study will not be developed further. The proofs, code and text were developed with AI assistance. No human expert has verified the proofs, and nothing was run on quantum hardware.

## Results

| Result | Statement |
| --- | --- |
| Crossover (Theorem 1) | If $a$ is the probability that a shot has no fault and $a\sqrt{k}\to b$, then the distance between $k$ noisy shots and fair bits tends to $2\Phi(b/2)-1$. |
| Calibration (Theorem 2) | Reversed runs suffice once their number exceeds $\log m$ by any growing factor, and this is necessary. With ordinary output alone the number must grow faster than $k$. |
| 128 qubits, 128 shots (Theorem 3) | After 1,024 reversed runs, the generator uses fewer than 12 ideal circuit runs on average and misses the target by less than 0.0081 nats. Every model whose log probability has interactions of at most 14 bits misses it by more than 0.412 nats. |
| Faults inside the circuit (Theorem 4) | The noisy output equals a mixture of the ideal output and fair bits, with an error that is small even compared with the weak remaining signal. |
| Arbitrary classical algorithms (Theorem 5) | Under the estimation hypothesis, no polynomial-time classical algorithm trained on reversed runs can match the target. |

The results of Theorem 3 are averages over random circuits, gate orders and calibration data. $\Phi$ is the normal distribution function.

In exact simulations of 8 to 14 qubits, with as many shots per batch as qubits, the generator is closer to the noisy device than a fitted Ising model. The table gives the total variation distance, where lower is better.

| Qubits | Fair bits | Ising model | Generator, 16 reversed runs | Generator, 64 reversed runs |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 0.397 | 0.332 | 0.135 | 0.110 |
| 10 | 0.394 | 0.362 | 0.140 | 0.112 |
| 12 | 0.387 | 0.372 | 0.133 | 0.103 |
| 14 | 0.382 | 0.376 | 0.126 | 0.091 |

## Limits

- **The hypothesis behind Theorem 5 is unproven.** It says that output probabilities of random IQP circuits are hard to estimate on average. It follows from Conjecture 2 of [Bremner, Montanaro and Shepherd](https://arxiv.org/abs/1504.07999) if the polynomial hierarchy does not collapse. That conjecture is open.
- **The factor of 50 at 128 qubits is in effect a comparison with coin flips.** For almost all circuits, models with interactions of at most 14 bits do no better than fair bits. Models with hidden variables are not covered.
- **One simple noise model.** All pair gates have the same error rate and independent depolarizing errors, and single-qubit gates and readout are ideal. The logarithmic count relies on this form of the errors.
- **The generator needs ideal quantum samples.** The paper does not count the cost of producing them.
- **Weak noise.** The whole circuit has about $\log m$ faults. With constant noise on every qubit, such circuits are [easy to simulate classically](https://arxiv.org/abs/1610.01808).

## Earlier work

Running a circuit forwards and then backwards to measure its noise is an established idea ([Emerson, Alicki and Życzkowski](https://arxiv.org/abs/quant-ph/0503243); [mirror circuits](https://arxiv.org/abs/2112.09853)). The description of noisy output as ideal samples mixed with uniform bits comes from random circuit sampling ([Dalzell, Hunter-Jones and Brandão](https://arxiv.org/abs/2111.14907)). The same literature gives the number of ordinary shots needed to estimate a small fidelity ([Liu and colleagues](https://arxiv.org/abs/2105.05232)). [Hangleiter and colleagues](https://arxiv.org/abs/2404.19005) analysed average scores of related noisy IQP circuits.

A limited literature search did not find the following: the error bound for this dense ensemble relative to the surviving signal, the crossover formula for a batch from one circuit, the comparison of reversed and ordinary calibration within one model, and the finite 128-qubit bound. This does not establish priority.

## Reproduce the checks

Run the commands from `checks/`. They need Python 3.10 or later with NumPy, and a C++17 compiler. Keep Python assertions enabled, because the certificate relies on them. Stored outputs are in [`checks/results/`](checks/results/).

```sh
mkdir -p build
for p in exact batch bridge; do c++ -O3 -std=c++17 dense/$p.cpp -o build/$p; done
```

| Item | Command | Stored output |
| --- | --- | --- |
| Theorem 3, exact interval arithmetic | `python3 -B dense/certificate.py` | `finite_certificate.txt` |
| Table above and Figure 2a | `python3 -B dense/learn.py --run` (writes `build/deployment.csv`) | `deployment_benchmark.csv` |
| Figure 2b | `build/bridge m draws 231221 lex`, then with `round` | `paths.csv` |
| Path formula against density matrices | `python3 -B dense/check_paths.py` | `density_check.txt` |
| Simulator against density matrices | `python3 -B dense/learn.py` | `learn_check.txt` |
| Figure 2 plot (needs Matplotlib) | `python3 -B dense/figures.py` | `../figures/learning.pdf` |
| Supporting data: ideal output and simple readout noise | `build/batch 8 32 50000 261221`, the same for 12, 16 and 20, and `build/batch 24 12 50000 261221` | `iqp8.csv` to `iqp24.csv` |
| Check of the supporting data | `python3 -B dense/check.py` | `batch_check.txt` |

In `paths.csv` the number of draws is 100,000 for up to 64 qubits, 32,000 for 96 to 192 and 10,000 above that. The two lines on products of pairs in the certificate are an additional bound that the paper does not use.

Before publication, the certificate and the three checks were rerun and are identical to the stored files. `paths.csv`, `iqp8.csv` and a sample of the main benchmark were also reproduced. The entries of the table were recomputed from the stored benchmark, which was not rerun in full. The numbers of Theorem 3 were confirmed by a separate calculation.

## How this paper was made

The first draft, dated 21 December 2026, was developed with OpenAI Codex in sessions directed by Markus Baumann. Claude (Anthropic) then checked the proofs, numbers and references. This led to a clearer account of earlier work, a link between the hypothesis of Theorem 5 and a published conjecture, a fixed-accuracy version of Theorem 2 and more precise conditions in several places. No theorem or number turned out to be wrong. Corrections are welcome as issues or pull requests.

## Cite this paper

Markus Baumann. *Learning a noisy quantum circuit by reversing pulse signs*. Research Marginalia, version 1.0, 23 December 2026. [Release iqp-echo-learning-v1.0](https://github.com/eybmits/research-marginalia/releases/tag/iqp-echo-learning-v1.0)

```bibtex
@misc{baumann2026iqpecholearning,
  author       = {Baumann, Markus},
  title        = {{Learning a noisy quantum circuit by reversing pulse signs}},
  year         = {2026},
  month        = dec,
  howpublished = {Research Marginalia, GitHub},
  url          = {https://github.com/eybmits/research-marginalia/releases/tag/iqp-echo-learning-v1.0},
  note         = {Version 1.0, 23 December 2026. Not peer reviewed}
}
```

The release keeps this version and its PDF fixed. The entry is also in [CITATION.bib](CITATION.bib).

[← Paper catalog](../../)
