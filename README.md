# Different critical exponents for Markov type and martingale type

Willy Nilsson · December 2026 · Version 2

Since [certXiv v1](https://certxiv.org/abs/certxiv:2612.00213v1), this version adds explicit parameters and an exponent interval in Appendix C, clarifies the two cotype conventions and expands the source comparisons. Two additional programs check the crossing argument on finite paths and the arithmetic of Appendix C. The main theorem statements are unchanged.

[Read the paper](paper.pdf) · [LaTeX source](paper.tex) · [Bibliography](references.bib) · [Source comparisons](SOURCES.md)

A reversible random walk looks the same going backwards in time. A martingale can use each new random sign to choose its next move, provided that move has mean zero given the past. Can these two tests of a space's geometry give different answers about how fast displacement grows? **They can, even when the reversible-walk inequality is nearly optimal.**

For each $1<p\le 2$ and $\epsilon>0$, the construction gives separable real Banach spaces with Markov type constant $M_p\le 1+\epsilon$ and a strictly smaller supremal martingale type exponent $r$. One may prescribe $r$ in a left neighborhood of $p$ and choose whether martingale type holds at $r$.

This answers the prescribed-exponent converse recorded in [Pisier's 2011 IHP notes, p. 220](https://webusers.imj-prg.fr/~gilles.pisier/ihp-pisier.pdf#page=224). The [superreflexivity theorem](https://doi.org/10.83295/8u3k-23gp) concerns existence of some nontrivial exponent. That fact is consistent with the separation here.

## Reading the proof

| Question | Where to look |
| --- | --- |
| What is the precise separation? | Theorems 1 and 2, page 2 |
| How can a martingale exploit a branch? | Section 2, Figure 1 and the sign construction |
| What keeps the walk from doing the same thing? | Proposition 6, Lemma 7, Proposition 11 and the argument in Sections 5 and 6 |
| What if the branch is chosen after seeing the walk? | Equations (26) and (28), the conditional calculation in Section 6.1 and Figure 2 |
| How are the exponents and endpoints determined? | Equation (39) and Section 7.4 |
| How close can the quadratic constant get to one? | Proposition 13, page 23 |
| What happens under duality? | Corollary 14 and the sharp discrepancy coefficient after (49) |
| How many level bins suffice? | Appendix C, pp. 35–37. Equation (59) gives the guaranteed interval and (60) gives the order estimate. |
| What can be computed exactly? | Appendix B, Proposition 16 and equation (58) |

At $p=2$ the largest reciprocal gap under the stated constant bound is of order $\epsilon$ as $\epsilon$ decreases to zero. The space may depend on $\epsilon$. The full region of possible exponent pairs and the sharp order in the subsequence problem in Section 4 remain open here. The exact optimization in Appendix B concerns single-coordinate increments under the stated hypotheses. General martingale constants are determined up to factors depending only on $p$.

## A concrete choice

For $1<p\le 2$, put $m=\lceil 128/(p-1)\rceil$, $L=2^{18+6m}$ and $\epsilon_*=\min(\epsilon,1)$. The proof works with $b=2^L$ level bins and $\sigma=1/(2pL)$. It realizes either endpoint behavior for every

$$0<\frac1r-\frac1p<\frac{\log_2(1+\epsilon_*)}{2L(5+6L)}.$$

At $p=2$, this yields an example with reciprocal gap greater than $2^{-1576}\epsilon$ for $0<\epsilon\le1$. This conservative constant makes the proof explicit. We have no reason to think the number of bins must be so large. The underlying tree is binary throughout.

## Reproduce the checks

Use Python 3.12 with the standard library. Run from the repository root with assertions enabled.

~~~sh
python3.12 -I -B verify.py
python3.12 -I -B verify_crossings.py
python3.12 -I -B verify_order.py
python3.12 -I -B verify_rays.py
python3.12 -I -B verify_optimum.py
python3.12 -I -B verify_parameters.py
~~~

[The replay manifest](certxiv.json) lists all six programs. They need no network, writes or third-party packages. Each exits with an error on a failed assertion. The rational and integer checks have the following scope.

| File | Expected results |
| --- | --- |
| [verify.py](verify.py) | First-step identities on 36 finite reversible networks, seven tree fillings and 64 two-state discrepancy checks, including tests where replacing 2 by 2.001 fails. |
| [verify_crossings.py](verify_crossings.py) | 6,142 complete lists, 4,752 ordered cuts and 2,717 positive cells indexed by the two outer lengths and the middle list. Includes 441 coincident cuts at zero killing and separate exact systems for unbounded lengths. |
| [verify_order.py](verify_order.py) | Direct enumeration of disjoint strictly increasing subsequences and tests of the deterministic inequalities in Appendix A on 3,787 words, allowing ties. |
| [verify_rays.py](verify_rays.py) | 338 aligned branches, 274 coordinate vectors, 25,930 signed arrays, 135 projection and quotient tests and 17 packing comparisons. The full squared branch ratios at heights 1, 2, 4 and 8 are $1,18/13,244/129,2952/1157$. |
| [verify_optimum.py](verify_optimum.py) | 798 trials across 54 cases. Two implementations of the tree recursion agree with an independent test of positive definiteness by rational elimination. The partially filled example satisfies $3.27380<\Lambda_4(3)<3.27381$. |
| [verify_parameters.py](verify_parameters.py) | Arithmetic of Appendix C, including the 14 contributions, the induction bound and the quadratic coefficient. Five exact exponents and 8,065 ceiling values are additional checks. |

The mathematical proof is written in the paper. These finite checks cannot establish uniform estimates, limiting arguments, the full optimization theorem or the infinite-dimensional separation. There is no claim of Lean verification or independent human peer review.

## Rebuild the article

The source is self-contained, including both figures and the typeset references. Use a TeX Live installation with pdfLaTeX, Latin Modern, TikZ, the AMS packages, mathtools, geometry, microtype, titlesec, enumitem, caption, xcolor and hyperref. The separate BibTeX file is for reference checking.

~~~sh
mkdir -p build
for pass in 1 2 3
do
  pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory=build paper.tex || exit 1
done
~~~

This edition was built with TeX Live 2026. A rebuild may have different PDF timestamps and internal identifiers.

## Provenance

The [earlier public draft](https://github.com/WillyNilsson/ResearchReplay/blob/26930e922814860d5be1d6a94dd6f925f0f4c816/banach-geometry/embeddings/papers/separation.pdf) and the [research notes](https://github.com/WillyNilsson/ResearchReplay/tree/1a49df7b61e5cb1547ee68a9116ca8ecd73f6e8c/research-notes/02-markov) document the development of this work.

Willy Nilsson directed the project and takes responsibility for the article. OpenAI ChatGPT and Codex contributed substantially to the mathematics, writing, review and code. The published edition is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

## Addendum on the maximum in Proposition 13

[Two-page supplement](supplement/attainment.pdf) · [TeX](supplement/attainment.tex) · [Published v2](https://certxiv.org/abs/certxiv:2612.00213v2)

The proposition in the article bounds a supremum. The supplement proves that a single separable space attains it and simultaneously realizes the worst finite martingale constants at every length and exponent in the stated class. This leaves its exact numerical value open. It also supplies two details of the uniform estimates in the article.

The supplement was written after the v2 review. It is a written argument and is outside the venue replay. The article, checks and replay manifest are unchanged. The author and AI disclosure above and the same CC BY 4.0 licence apply.
