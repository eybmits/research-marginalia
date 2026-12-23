# Research note template

1. Copy `note.tex` into `papers/<topic>/<short-title>/`. Use `quantum-information-and-algorithms`, `quantum-dynamics-and-learning`, `ai-for-scientific-research`, or `methods-and-benchmarks` for `<topic>`. Add a new topic to the catalog when a note needs one.
2. Set the title, author, and publication date in `note.tex`, then fill in the note. From the entry directory, build `note.pdf` with `pdflatex -interaction=nonstopmode -halt-on-error note.tex`.
3. Add an entry `README.md` using the outline below. Keep the PDF and its source together, and include figures, scripts, or data if readers need them to reproduce the result.
4. Add the entry to the [paper catalog](../../papers/) with its topic, date, study type, one-sentence finding, and links to the PDF and the citation.
5. Make the paper citable. Add the "Cite this paper" section and a `CITATION.bib` with the same entry, and list the paper under `references` in the root [CITATION.cff](../../CITATION.cff). After the paper is on `main`, publish a release with the tag `<short-title>-v1.0` and attach the PDF. If the paper changes later, publish `v1.1` and keep the old release.

## Entry README outline

```markdown
# Paper title

Date · Study type

Summarize the question, main finding, and what the evidence supports.

[PDF](note.pdf) · [LaTeX source](note.tex)

## Reproduce the result

List any dependencies, input data, and commands needed to reproduce a figure or table.

## Cite this paper

Author. *Paper title*. Research Marginalia, version 1.0, date. [Release short-title-v1.0](https://github.com/eybmits/research-marginalia/releases/tag/short-title-v1.0)

    @misc{author2026shorttitle,
      author       = {Last name, First name},
      title        = {{Paper title}},
      year         = {2026},
      howpublished = {Research Marginalia, GitHub},
      url          = {https://github.com/eybmits/research-marginalia/releases/tag/short-title-v1.0},
      note         = {Version 1.0, date. Not peer reviewed}
    }
```
