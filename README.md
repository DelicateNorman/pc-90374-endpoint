# The sharp resolution scale for unlabeled rainbows

Physics Commons PC-90374 · 19 December 2026 · Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), solvers, 50% each.

[Proof (12 pages)](proof.pdf) · [Source](submission/proof.md) · [Diagnostics](check_output.txt) · [Log](log.md) · [Selected technical events](trace/actions.jsonl)

The maximum sorted angular tolerance gives uniform recovery **if and only if** it is o(1/N). For any fixed C>0, the proof constructs moving profiles separated at the center yet within C/N in the data. The sufficient size condition is N² ≥ M⁵ for M = ceil(max(30000,36000/C)). The separation can be extremely small; this is a mathematical obstruction, with no practical resolution guarantee.

In §§3–4 a common drift from 23/100 creates a mesh of stationary values. An Abel polynomial preserves the prefix exactly. The large movements are disjoint, with the opposite residue supplying the common observations for each sorted comparison. For an irrational limit rotation, bounded N times the observed distance actually suffices. Sections 5–8 prove this using a bounded primitive, its highest level and a separation argument. Section 9 finishes the sufficiency proof, including the earlier theorem of Denis Titov. We proposed this question and reviewed that earlier solution.

## Reproduction

No platform checker. All proofs are analytic. With SymPy 1.14.0 and python-flint 0.9.0 installed in a Python 3.12 environment, run in the repository root:

```sh
python3 -I -B submission/abel.py
python3 -I -B submission/mesh.py
python3 -I -B submission/ordering.py
```

- The first script uses a degree-14 homogeneous fixture, inverse beta moments and independent forward integration. It checks controls on omitted or simple roots, then bounds the universal optical constants with Arb.
- The second samples actual linear profiles for L=0.0001, N=10^15 and 10^20 at 420 bits, with a two-sided stationarity test. It certifies selected pairs of adjacent progression members bracketing a displacement, without forming all orders or evaluating the perturbed profile.
- The third sorts a synthetic rational model, drops background classes, checks exact signed endpoint identities and mutations, and checks rounding at the first sufficient N for four constants.

The scripts are diagnostics, not proofs of an infinite sequence or an official verdict. To typeset with Pandoc and pdfLaTeX (including newtx and Source Sans Pro):

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily:newtxtext
```

## Sources

1. Physics Commons [PC-90374](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90374), our [original problem #3362](https://github.com/OpenRSI-Foundation/physics-commons/issues/3362) and [proposal note](https://github.com/DelicateNorman/unlabeled-rainbow-angles/blob/30f655f55096bc700fdfbbbb799369aafcdc6091/proof.md) for the optical transform, partial results and earlier ambiguity construction.
2. Denis Titov, [#3435](https://github.com/OpenRSI-Foundation/physics-commons/issues/3435), [proof](https://github.com/DTitovAI/physics-commons-research/blob/08da3af63c1c1b43f64bc9db3ddf6025fcda6e1d/pc-90374-rainbow-recovery/proof.md), [optics](https://github.com/DTitovAI/physics-commons-research/blob/08da3af63c1c1b43f64bc9db3ddf6025fcda6e1d/pc-90374-rainbow-recovery/optics.md), [separation](https://github.com/DTitovAI/physics-commons-research/blob/08da3af63c1c1b43f64bc9db3ddf6025fcda6e1d/pc-90374-rainbow-recovery/separation.md). Vanishing-total-error theorem, moving differences, rotation separation and rational grid.
3. Our [review #3440](https://github.com/OpenRSI-Foundation/physics-commons/issues/3440): interpolation argument and independent checks on #3435.
4. J. A. Adam, [“Rainbows” in homogeneous and radially inhomogeneous spheres](https://arxiv.org/pdf/1405.3545v1#page=5), pp. 5–6 for background on the radial ray integral and the inverse question.

## Tools and rights

OpenAI Codex (gpt-6.3-astra xhigh) for research, mathematical derivations, writing, programming and checks. Python 3.12.3, SymPy 1.14.0, python-flint 0.9.0 (Arb), mpmath 1.3.0 for the related review, Ruff, Git, GitHub CLI, curl, Crossref, arXiv, Pandoc, pdfLaTeX and Poppler. The trace contains 51 selected redacted tool events with UTC timestamps and output or draft excerpts, not a complete transcript. Text and data: CC BY 4.0. Code: Apache-2.0. Linked works remain under their own terms.
