# A sharp overlap threshold for icosahedral shells and a density bound for Lennard-Jones clusters

**Hans Han** · Research preprint · 12 December 2026

[Read the paper (PDF)](Han_Icosahedral_Shells.pdf) · [LaTeX source](main.tex) · [Download the source bundle](Han_Icosahedral_Shells_arXiv.zip) · [19-site coordinates](anc/boundary19.csv)

How closely can two adjacent shells approximate regular icosahedra? For equal template radii, mutual incidence of the centers and a separation of at least 0.724 template radii, the manuscript derives a sharp displacement threshold of approximately **3.5191%**. A 19-site configuration attains it.

The second result uses a different criterion based on 42 selected interactions. The proposed upper bound on the fraction of qualifying centers is $1/4 + 1.139\\Delta_X$, where $\\Delta_X$ measures the excess full energy per particle over the unrestricted infimum.

## Open question

Does this fraction tend to zero along every sequence whose mean energy approaches the infimum? See **Conjecture 7 in Section 5**. The general three-dimensional crystallization problem remains open in this work.

## Reproduce the finite checks

Use Python 3.9 or later with assertions enabled. No third-party dependencies are required.

```sh
cd anc
python3 -B verify_frontier.py
python3 -B verify_short.py
```

The first command regenerates the coordinate CSV. See [verification notes](anc/README.txt) for the data layout. To typeset the paper, run `pdflatex main.tex` twice from the repository root.

## Review status

This manuscript has not been independently peer reviewed. It discloses extensive AI assistance. The scripts check finite inequalities and do not certify the entire proof. Independent checks, corrections and counterexamples are welcome via [Issues](https://github.com/Hans-han/icosahedral-shells/issues).
