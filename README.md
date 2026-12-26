# Optimal amplification near a cellular Euler flow

[18-page note](proof.pdf) · [Text](proof.md) · [Research log](log.md) · [29 selected UTC events](trace.jsonl)

On the square torus, can a genuine Euler trajectory saturate the leading coefficient allowed by enstrophy, energy and the full vorticity distribution? We measure distance to the translation orbit of cos x + cos y. The proposed equality remains open. Results for review include the static coefficient, concentration necessary for saturation, lower constructions attaining the order of growth in both degenerate cases, and an exclusion of transverse travelling waves near a shear.

![Saddle geometry and the scaled distribution gap](saddles.png)

## Finite example

With Python 3.12.3 the standard library suffices:

```sh
python segment.py example.json
```

In [example.json](example.json) the duration is 1/3. The input is a list of Fourier sums, one per power of normalized time starting at power zero. Each entry [p,q,c] represents c exp(i(px+qy)); supply both frequencies of a pair with the same real rational coefficient, using integers or rational strings. The mean must vanish. The checker computes an upper bound on the initial distance and a lower bound on the true endpoint distance from this polynomial's initial data. It reports outward values in units of 10 to the power −16. The endpoint lower bound here exceeds 0.03155113, starting at 1/32. See §17. The polynomial need not solve Euler; the true solution is controlled by the full residual. A zero lower bound is inconclusive.

## Reproduction and controls

```sh
python -m pip install python-flint==0.9.0 scipy==1.18.1 numpy==2.5.5 mpmath==1.3.0 matplotlib==3.11.2
python audit.py
python saddle.py
python cuts.py
python linear.py
python figure.py
```

The audit computes the segment interactions by a second summation, with a different rational library. The remaining scripts check formulas and illustrate asymptotics. None extrapolates a finite computation to arbitrarily small perturbations. Run `python jet.py` in a scratch copy to regenerate example.json.

With Pandoc and TeX Live:

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions including supervision and computing resources. Original text and data [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); code [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
