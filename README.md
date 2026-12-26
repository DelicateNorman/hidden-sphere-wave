# Ten spheres and an incommensurate motion

[Fourteen-page note](proof.pdf) · [Source](proof.md) · [Selected checks](trace.jsonl)

[Klatt et al., 19 Dec 2026](https://arxiv.org/abs/2612.32237v1), after Proposition 2 and in Section VI, ask whether a three-dimensional equal-sphere packing can be strictly jammed in every finite cell and still have a nontrivial translation-invariant motion. Our construction for review answers that **existence** question affirmatively, even with saturation. We ask for the **minimum number of spheres per primitive cell** subject to the two precise tests in Section 2 and saturation. Our bounds are 3 to 10 inclusive.

![Ten projected columns; contact between stacks of different heights](stack.png)

The axes in the right panel are physical. The left panel marks columns, not spheres drawn to scale. An unlike-color link gives two contacts per period. The baseline aligned stack has extra sliding freedoms and is not our construction. The 2D ten-disk example of Klatt et al. supplied the combinatorial pattern; the new projected lengths, coordinates and exceptional phase differ.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), proposers, equal contributions (50% each), including supervision and computing resources.

## Verification

Python 3.12.3 with SymPy 1.14.0. Keep assertions enabled. No search or external files are needed to verify the construction.

```sh
python3 geometry.py
python3 bloch.py
python3 direct.py
python3 full.py
```

- **model.py** sets up Section 4 and the ordered list of 22 links from Section 5. The planar Bloch variables z,w are the inverse first character and the second character, respectively. The choice of velocity variable absorbs the factor √2.
- **geometry.py** exhausts nearby shifts with exact comparisons, checks primitivity, covers 196 boxes using integer floors, tests the two directions and cycle conditions on the 16 split links, and obtains rank 21 with an exact positive stress. The intercolumn contribution to the vertical diagonal of the stress tensor is −8/11+59√5/110.
- **bloch.py** computes the maximal minors after restricting to seven unknowns. Constants alone suffice for the span test. The 32 nonzero normalized minors span a 14-dimensional space containing (z−1)² and (w−1)²(w²−(1−4√5/5)w+1). All vanish on the claimed exceptional phases. An alteration of one minor fails.
- **direct.py** independently constructs full 20-column rows from the positions and shifts. It uses fraction-free elimination on integer pairs in the quadratic ring. All 1,260 determinant values agree up to a common nonzero factor with the unnormalized polynomials of the reduced computation. Values off the unit circle are used on purpose for interpolation.
- **full.py** re-enumerates the 48 three-dimensional contacts, includes all six strain variables and verifies rank 33 and isotropic stress. It rejects 48 single pressure alterations. Substituting the exact exceptional phase by its multiplication matrix over the real quadratic field gives rank 58 on 60 columns. It checks the two kernel columns and zero vertical amplitudes.

These are finite checks. The arguments for all supercells, the stationary finite motion and the exclusion of primitive populations one and two are in the note and require mathematical review. No discretization of the set of phase characters is used for the proof.

## Status and reproducibility

We checked the literature and Physics Commons on 26 December 2026 for strict and consistent jamming, phase-periodic flexes and incommensurate motions. We read [Connelly, Shen and Smith](https://arxiv.org/abs/1301.0664) and the new Klatt et al. preprint, and checked bibliographic records including Crossref, OpenAlex and DataCite. Some queries timed out or were rate limited. We did not locate a solution of the minimum-population problem. The density target in [Problem 16, e.g. issue 733](https://github.com/OpenRSI-Foundation/physics-commons/issues/733) and the hyperuniformity questions in PC-1329 and PC-6096 are different objectives.

Rebuilding the figure needs Matplotlib and NumPy; the note uses Pandoc and TeX Live:

```sh
python3 draw.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation, code, checks and writing. The trace gives selected redacted technical outputs, including the initial numerical search, not a full transcript. Text, image and data: CC BY 4.0. Code: Apache-2.0.
