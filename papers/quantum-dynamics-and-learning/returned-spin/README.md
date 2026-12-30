# Can you tell from outside whether a hidden memory is quantum?

**Paper title:** Returned spin reveals quantum memory

30 December 2026 · Theory paper

An environment that remembers acts back on whatever touches it. Sometimes its memory could be replaced by a notebook: measure, write down the result, act on it later. Sometimes it could not, because the environment stores quantum information. This paper asks how to tell the two apart when only the spins that pass by can be prepared and measured.

**Send fresh, randomly oriented spins past the memory, one after the other. If the memory is classical between contacts, later spins get back at most half of the polarization that earlier spins lost, unless the outputs carry extra noise.** In symbols, $2R\le A+X$, with absorbed spin $A$, returned spin $R$ and excess output noise $X$. This holds for any contact and any memory size. An initially random environment of $m$ spins that conserves total spin returns all but at most $6m$, so it eventually breaks the limit.

The limit adds up the echoes at all delays and along three axes. It can therefore reveal a quantum memory even when no single delay shows one on its own.

Breaking the limit proves that the memory was not classical at every step. Staying below it proves nothing. The noise term is essential: without it the statement is false, because a classical record can be copied into many outputs and then return 91% in one example.

[13-page paper: Letter and Supplemental Material (PDF)](paper.pdf) · [LaTeX source of the Letter](paper.tex) · [LaTeX source of the supplement](supplement.tex) · [Checks and data](checks/) · [What else was tried](RESEARCH_LOG.md) · [Notes for follow-up work](notes/) · [Cite](#cite-this-paper)

> **Status: finished, not peer reviewed, free to take over.** This study will not be developed further. Claude (Anthropic) developed the proofs, and a separate AI reviewer re-derived all three theorems. No human expert has verified them, and there is no experiment. A reader who wants to check one thing should start with Theorem 1 (proof on [p. 6](paper.pdf#page=6)), because the test rests on it.

## Results

| Result | Statement | Proof |
| --- | --- | --- |
| Classical limit (Theorem 1) | Every memory that is reduced to a classical record between contacts obeys $2R\le A+X$. | [p. 6](paper.pdf#page=6) |
| Sharpness | An XY contact with one hidden qubit, measured after every contact, reaches $R/A\to\frac12$ for weak contact. | [p. 8](paper.pdf#page=8) |
| Coherent environments (Theorem 2) | An initially random environment of $m$ spins that conserves total spin has $0\le A-R\le 6m$ for every stream length. | [p. 9](paper.pdf#page=9) |
| Hidden from single delays (Theorem 3) | In a well-mixed environment with noise $\gamma$ per contact between about $2/m^3$ and $1/(m+1)$, no single delay used alone shows quantum memory. The returned spin does. | [p. 10](paper.pdf#page=10) |
| Run length | A memory that becomes classical at fixed moments, at least once every $k$ contacts, obeys a weaker limit. For weak noise the data exclude it up to about $k\simeq\gamma^{-1/2}$. | [p. 7](paper.pdf#page=7) |

In a simulated experiment with one hidden qubit, 40 contacts, 300 runs per axis and 1% errors in memory and readout, the test quantity is $W=1.51\pm0.05$. A classical memory cannot exceed 0.

## What is new, and what is not

The core of Theorem 1 is known. Processes with classical memory are separable across their time steps ([Giarmatzi and Costa](https://doi.org/10.22331/q-2021-04-26-440)), and total-spin variances detect entanglement ([Hofmann and Takeuchi](https://doi.org/10.1103/PhysRevA.68.032103), [Tóth et al.](https://doi.org/10.1103/PhysRevLett.99.250405)). That quantum memory can escape every two-time test was shown, with an experiment, by [Beyer et al.](https://arxiv.org/abs/2611.17268)

A limited literature search did not find the balance of absorbed and returned spin, the factor one half for any contact and memory size, the comparison in Theorem 3, or the run-length version.

## Limits

- **Trusted devices.** Preparation, measurement and reset must be trusted. A classical device that knows the measured axis can cheat.
- **Theorem 3 is narrow.** It holds for one idealised model and for a single delay without other outputs. A single-delay test that also selects on all other outputs tolerates noise up to about $2/m^2$. That is still below $1/(m+1)$, but only one family of such tests was tried.
- **Weak contact is hard to measure.** The large noise tolerance concerns noise in the memory. At the weakest contact studied, a readout error of about 0.2% hides the signal and about 20,000 runs per axis are needed. Strong contact is the practical regime.
- **Blind spots.** Some quantum memories stay below the limit, for example one coupled through an XY contact, or a chaotic environment without conserved spin.

## Open problems

These are starting points for anyone who wants to continue. Reusing, extending or correcting this work needs no permission.

1. **Measure it.** The smallest version needs one hidden qubit, one port qubit that is reset between contacts, an exchange gate, and random product inputs. Existing data with mid-circuit reset might already be enough.
2. **Close Theorem 3.** Does the returned spin still win against every single-delay test that may use the other outputs?
3. **Tighten the run-length limit.** For $k=2$ the proof allows $R/A$ up to $\frac23$, but the best memory found by a small search reaches 0.49. What is the true limit, and does it hold when the memory becomes classical at random moments?
4. **Remove the blind spots.** Is there an equally simple quantity that sees a coherent XY memory?
5. **Go beyond spin one-half.** Analogous limits should exist for larger spins, bosonic modes and other charges that do not commute. None is proved here.

[Notes for follow-up work](notes/) holds three related results that did not fit into the paper.

## Reproduce the results

Run the commands from `checks/`. They were run with Python 3.13, NumPy 2.3 and SciPy 1.16; only `figures.py` needs Matplotlib. Outputs are stored in [`checks/outputs/`](checks/outputs/) and the data behind the figures in [`checks/records/`](checks/records/).

```sh
python3 check.py 1 1 4000              # Theorem 1 on 4000 random devices; arguments: seed, k, number of devices
python3 half.py random 2 2 1 6000      # Theorem 1 and its version at each frequency on stationary devices; also random 5 1 1 6000
python3 half.py ratio 4 1 1 12         # how close an optimised classical memory comes to one half
python3 blocks.py                      # sharpness, and the best memories found for k > 1
python3 returnall.py                   # Theorem 2 on chains, stars and all-to-all networks
python3 mixed.py                       # Theorem 3 on small environments, and its thresholds
python3 conditioned.py 10              # single delays that also use the other outputs; argument: hidden spins (3, 4, 5, 10, 20, 40)
python3 compare.py 1 0.05,0.1,0.2,0.4  # noise tolerance; arguments: hidden spins, contact times
python3 background.py                  # the chain of Figure 2 with the other inputs fixed
python3 referee.py                     # why the noise term is needed; stream lengths; the XY contact
python3 data.py                        # data behind the figures and the simulated experiment
python3 figures.py                     # Figures 1, 2 and S1
```

Most take seconds; `data.py` and `check.py` take one to two minutes. `echo.py` is a helper module and also holds the check of an earlier version of the law.

Before publication the checks were rerun from this folder. `background.py`, `blocks.py`, `conditioned.py`, `data.py`, `mixed.py`, `referee.py` and `returnall.py` reproduced the stored outputs exactly, and `figures.py` the figures. `check.py` was rerun for one of its four stored runs, `compare.py` for 9 of its 26 rows, and `half.py` for three cases, with no violation. The seeds of some stored `check.py` and `half.py` runs were not recorded.

To rebuild the PDF, run `sh build.sh` in this directory. It needs a TeX distribution with REVTeX 4.2 and Python 3 with `pypdf`.

## Related papers in this collection

- [How much classical memory is a noisy quantum memory worth?](../noisy-quantum-memory/) counts the classical bits needed to match a quantum memory. Here the size of the classical memory does not matter.
- [The price of forgetting](../price-of-forgetting/) bounds the memory of reservoirs by their forgetting time.

## How this paper was made

The study was carried out with Claude (Anthropic), an AI system, in sessions directed by Markus Baumann. Claude developed the results, proofs, code and text, and separate AI reviewers tried to break them. The last review found the theorems correct and about ten errors in the claims around them. These were corrected, and the corrected text was not reviewed again. The [research log](RESEARCH_LOG.md) lists what was withdrawn and what was not checked. Corrections and continuations are welcome as issues or pull requests.

## License

Free to use, share and build on, with credit: text, figures and data under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under the MIT License. See [LICENSE.md](LICENSE.md).

## Cite this paper

Markus Baumann. *Returned spin reveals quantum memory*. Research Marginalia, version 1.0, 30 December 2026. [Release returned-spin-v1.0](https://github.com/eybmits/research-marginalia/releases/tag/returned-spin-v1.0)

```bibtex
@misc{baumann2026returnedspin,
  author       = {Baumann, Markus},
  title        = {{Returned spin reveals quantum memory}},
  year         = {2026},
  month        = dec,
  howpublished = {Research Marginalia, GitHub},
  url          = {https://github.com/eybmits/research-marginalia/releases/tag/returned-spin-v1.0},
  note         = {Version 1.0, 30 December 2026. Not peer reviewed}
}
```

The release keeps this version and its PDF fixed. The entry is also in [CITATION.bib](CITATION.bib).

[← Paper catalog](../../)
