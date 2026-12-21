# How much of a past survives replay?

Jouni Helminen · [Preprint](main.pdf) · [Source](main.tex)

We study the order information available from repeated executions with selected events omitted. We distinguish persistent handles from an anonymous endpoint and give indistinguishable histories.

## Reproduction

Run from this directory in a clean Python 3.12 environment with pdfLaTeX available.

```sh
python3 -m pip install numpy pytest
python3 -B -W error -m pytest -q
pdflatex main.tex
pdflatex main.tex
```

This unrefereed draft was developed with AI assistance in research, code
and writing. The finite checks cover examples and identities. They do
not constitute formal verification of the general mathematical arguments.

Manuscript [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · Code [MIT](LICENSE)
