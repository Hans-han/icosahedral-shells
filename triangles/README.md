# A sharp triangle bound for contact graphs of near-regular icosahedral shells

Hans Han · 13 December 2026 · Preprint for independent review

[Read the PDF](Han_Triangle_Contacts.pdf) · [LaTeX source](main.tex) · [Source archive and checks](Han_Triangle_Contacts_arXiv.zip) · [46-site coordinates](anc/K4.xyz)

If two icosahedral shells share a site, how many other shells can touch both? Under the separation and fit conditions below, at most **two**. Four shells on 46 sites achieve equality.

The model requires distinct centers, minimum site separation 0.756, template radius 0.96966241, and maximum displacement 0.004 per vertex. Edges represent a shared site. This geometric statement assumes the fits and does not resolve 3D crystallization.

In the free, isolated 46-site example, moving each site by up to 0.007 still leaves a direction of decreasing Lennard–Jones energy. This test uses a different tolerance, measured from the entire reference cluster.

## Verification

Extract the source archive and run the following from its root with Python 3.9+ and a C++17 compiler.

```sh
python3 -B anc/run.py
```

[Verification protocol](anc/README.txt) · [Recorded output](anc/verification.txt)

The finite calculations are computer-assisted. The manuscript discloses substantial OpenAI ChatGPT assistance and has not been independently peer reviewed. Corrections and counterexamples are welcome via [Issues](https://github.com/Hans-han/icosahedral-shells/issues).
