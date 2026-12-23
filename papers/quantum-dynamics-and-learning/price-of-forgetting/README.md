# Why forgetting limits the advantage of quantum memory

**Paper title:** The price of forgetting: quantum memory advantage in reservoirs with fading memory

19 December 2026 · Theory paper

A reservoir computer needs a fading memory: after enough inputs, its state must depend on the inputs and not on where it started. A quantum memory advantage needs the opposite, information that is kept coherently. This paper asks how much advantage a quantum reservoir can keep if it forgets its initial state on every input sequence and is read out one measurement shot per step. The yardstick is the memory that a classical machine needs to reproduce the reservoir's outputs.

**Forgetting caps the advantage, and how tightly depends on the dynamics.** A reservoir that forgets within $T^\ast$ steps can be simulated by storing its last $T^\ast$ inputs and outcomes, so its advantage is at most $(b+m)T^\ast$ bits for $b$ input and $m$ output bits per step. Stabilizer reservoirs with $u$ memory qubits that forget in this sense never need more than $u(u+3)/2+1.26$ classical bits. A delay line that forgets after $u$ steps, the minimum with one measured qubit, still needs $2u$ classical bits, twice its number of memory qubits. A non-stabilizer reservoir built from the streaming algorithm for Boolean hidden matching needs $\Omega(2^{l/2})$ classical bits for $2l+3$ memory qubits, even when the classical machine only has to approximate the law of one output bit, but it forgets only after $2^{l+1}+l$ steps.

All results are proved in the paper, and exact simulations at small sizes check every construction. The reservoirs are designed rather than trained, and the dynamics is noiseless, so the paper does not show an advantage for an untrained reservoir. Whether uniform forgetting limits every stabilizer reservoir with a fixed alphabet to a constant-factor advantage remains open (Conjecture A below).

[15-page paper (PDF)](paper.pdf) · [LaTeX source](paper.tex) · [Bibliography](refs.bib) · [Verification scripts](checks/)

## Results

| Result | Statement | Relation to prior work |
| --- | --- | --- |
| Window bound (Theorem 5) | A reservoir that forgets within $T^\ast$ steps has a memory of at most $(b+m)T^\ast$ bits. | Elementary |
| Fixed size (Proposition 6) | Uniform forgetting on a $d$-dimensional memory takes at most $d(d-1)/2$ steps, so the memory is bounded at fixed size. | Not found |
| Stabilizer window (Theorem 10) | A stabilizer reservoir that forgets needs at most $u+\min(bT^\ast, u(u+1)/2+1.26)$ bits. | Elementary |
| Periodic inputs (Proposition 11) | A stabilizer reservoir forgets a periodic input within $u$ periods or never. | Essentially Ha and Huse |
| Scrambling (Proposition 12) | With a fresh random Clifford unitary at every step, the memory typically stays mixed for at least order $2^u$ steps: the median purification time is at least $2^u/7.6$. | Known up to constants |
| Delay line (Theorem 14) | It forgets after $u$ steps, yet exact classical simulators need $2u$ bits, and simulators with deterministic updates need $u\log_2 6$ bits even approximately. | Randomized lower bound not found; $2u$-bit model known |
| Rigidity (Lemma 16, Corollary 17) | For stabilizer reservoirs, simulators with deterministic updates need $2^M$ memory states even if they may err by less than $1/4$ per step. | Elementary |
| Counter reservoir (Proposition 18) | A non-stabilizer reservoir with an exact memory of about $2^{n-3}$ bits needs only $O(n)$ bits if small errors are allowed. | Not found |
| Hidden-matching reservoir (Theorem 20) | $2l+3$ memory qubits and $T^\ast=2^{l+1}+l$; every classical machine that reproduces the law of one output bit to within total variation $1/4-\delta$ needs $\Omega(2^{l/2})$ bits for fixed $\delta>0$. | Lower bound from Gavinsky et al.; reservoir not found |
| Cut formula (Proposition 25) | The Kraus rank at a cut counts the logical qubits of a subsystem code. | Not found |
| Conjecture A (Conjecture 24) | Uniform forgetting limits stabilizer reservoirs with a fixed alphabet to $O(u)$ bits. | Open |

## What is new, and what is not

The window bound is elementary. The periodic-input result is essentially due to Ha and Huse, and the scrambling result is known up to constants from Fidkowski, Haah and Hastings. The $2u$-bit classical model of the delay line is Spekkens's toy theory; Budroni, Fagundes and Kleinmann note that this theory can be simulated with two classical bits per toy bit. The exponential separation behind the hidden-matching reservoir is the one-way communication bound of Gavinsky, Kempe, Kerenidis, Raz and de Wolf; the paper recasts their streaming algorithm as a reservoir. [Ha and Huse](https://arxiv.org/abs/2609.25201) · [Fidkowski, Haah and Hastings](https://doi.org/10.22331/q-2021-01-17-382) · [Spekkens](https://doi.org/10.1103/PhysRevA.75.032110) · [Budroni, Fagundes and Kleinmann](https://doi.org/10.1088/1367-2630/ab3cb4) · [Gavinsky et al.](https://doi.org/10.1137/070706550)

A non-exhaustive literature search did not find the fixed-size bound $T^\ast\le d(d-1)/2$, the $2u$-bit lower bound against randomized exact simulators of the delay line, the counter reservoir, the hidden-matching reservoir with its exact forgetting time and its comparison with stabilizer reservoirs, or the subsystem-code form of Conjecture A.

## Open problem: does forgetting cap every stabilizer reservoir?

The delay line keeps $u\log_2 3$ bits beyond its $u$ memory qubits, while the stabilizer bound allows about $u^2/2$. The paper conjectures that the delay line is close to the best possible:

> **Conjecture A.** For every alphabet size $k$ there is a constant $c_k$ such that every stabilizer reservoir with $k$ letters that forgets on every input word visits at most $2^{c_k u}$ pure sign-free states. Its classical memory is then at most $(1+c_k)u$ bits.

A proof would make non-stabilizer dynamics necessary for an advantage that grows faster than the size at a fixed alphabet. A counterexample would be a family of stabilizer reservoirs that forget on every input and still visit $2^{\omega(u)}$ pure states. Either of two bounds would prove the conjecture: a forgetting time $T^\ast=O(u)$, or a radius $\rho=O(u)$, meaning that every reachable pure state is reached by a word of length $O(u)$. The paper restates the question in terms of subsystem codes and explains where the difficulty lies. [Paper, Sec. VIII](paper.pdf#page=10)

Searches over stabilizer reservoirs that forget on every input word found the following extremes. The row $u=2$, $k=2$ is exhaustive; the others are lower bounds. For comparison, the delay line restricted to $k$ bases has $N=k^u$, and the number $\lambda_u$ of all pure sign-free states is 15, 135, 2295 and 75735 for $u=2,\dots,5$.

| Memory qubits $u$ | Letters $k$ | Most pure states $N$ | $\log_2 N/u$ | Longest $T^\ast$ | Largest radius $\rho$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 2 | 5 | 1.16 | 3 | – |
| 2 | 3 | 9 | 1.58 | 4 | – |
| 3 | 2 | 15 | 1.30 | 7 | 7 |
| 3 | 3 | 37 | 1.74 | 12 | 9 |
| 4 | 2 | 46 | 1.38 | 16 | 11 |
| 4 | 3 | 101 | 1.66 | 20 | 11 |
| 5 | 2 | 63 | 1.20 | 17 | – |
| 5 | 3 | 279 | 1.62 | 19 | – |

In every row $\log_2 N/u$ lies between 1.16 and 1.74, consistent with the conjecture, while $\log_2\lambda_u$ grows quadratically in $u$. The evidence does not point to an easy proof, though: forgetting times reach $5u$, and the radius can equal the forgetting time. These sizes cannot decide whether either grows linearly or faster.

## Reproduce the checks

Run the following from `checks/`. `hm_reservoir.py`, `magic_dichotomy.py`, `reset_shift_register.py` and `shift_register.py` need NumPy; the other scripts use only the Python standard library. The checks were run with Python 3.13 and NumPy 2.5. Each command prints the output stored in `checks/outputs/` under the script's name, followed by its arguments where it takes any. The times are for one core.

```sh
python3 reset_shift_register.py          # delay line, Theorem 14 (42 s)
python3 shift_register.py                # closed-form delay line, Remark 15 (22 s)
python3 uniform_esp_search.py 3 1 60000  # random reservoirs that never forget, Sec. IV; also run with 4 1 and 4 2 (3-9 s each)
python3 tradeoff_checks.py               # annealed scrambling, Proposition 12 and Appendix A (20 s)
python3 tradeoff_scaling.py              # reservoirs with two fixed random Clifford unitaries, Sec. IV (3 s)
python3 magic_dichotomy.py B             # rigidity of stabilizer statistics, Lemma 16 (1 s)
python3 magic_dichotomy.py A             # counter reservoir, Table I (1 min)
python3 hm_reservoir.py                  # hidden-matching reservoir, Theorem 20 (1 min)
python3 cut_formula_check.py             # cut formula, Proposition 25 (1 s)
python3 relations.py exhaust2            # Table II, rows u = 2 (36 s)
python3 verify_evidence.py               # Table II, rows u >= 3, from the saved reservoirs (1 s)
```

`verify_evidence.py` recomputes the forgetting time, the number of pure states and the radius of every reservoir saved in `checks/records/`, and the rank profiles quoted in Sec. VIII. The searches that found those reservoirs are deterministic given their arguments; `sh run_searches.sh` repeats all 14 of them, which takes about an hour on four cores.

## How this paper was made

The paper was developed with Claude (Anthropic), an AI system, in sessions directed by Markus Baumann. Claude developed the constructions, proofs, numerical checks and text, and a separate AI-assisted review checked the proofs. Corrections, counterexamples and progress on Conjecture A are welcome as issues or pull requests.

## Cite this paper

Markus Baumann. *The price of forgetting: quantum memory advantage in reservoirs with fading memory*. Research Marginalia, version 1.0, 19 December 2026. [Release price-of-forgetting-v1.0](https://github.com/eybmits/research-marginalia/releases/tag/price-of-forgetting-v1.0)

```bibtex
@misc{baumann2026priceofforgetting,
  author       = {Baumann, Markus},
  title        = {{The price of forgetting: quantum memory advantage in reservoirs with fading memory}},
  year         = {2026},
  month        = dec,
  howpublished = {Research Marginalia, GitHub},
  url          = {https://github.com/eybmits/research-marginalia/releases/tag/price-of-forgetting-v1.0},
  note         = {Version 1.0, 19 December 2026. Not peer reviewed}
}
```

The release keeps this version and its PDF fixed. The entry is also in [CITATION.bib](CITATION.bib).

[← Paper catalog](../../)
