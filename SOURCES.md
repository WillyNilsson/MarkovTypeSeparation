# Source comparisons for the Markov type manuscript

These notes identify the statements used in the paper. They do not certify historical priority or reproduce third-party source files. Numbers of theorems and equations in the discussion refer to the indicated edition of each source. The paper's own equation numbers (1) through (58) are unchanged from [certXiv v1](https://certxiv.org/abs/certxiv:2612.00213v1).

## The converse in the introduction

**PisierIHP** · [IHP notes, February 2011, §9.3, printed pp. 218–220](https://webusers.imj-prg.fr/~gilles.pisier/ihp-pisier.pdf#page=224). Definition 9.9 uses the fixed-time inequality. The symmetric kernel there is taken relative to the invariant measure. In matrix notation the transition from $i$ to $j$ is the kernel entry multiplied by $\pi_j$. Theorem 9.10 gives Markov type $p$ from a power type $p$ smooth renorming. The next remark starts “The converse to Theorem 9.10 remains an open problem” and also raises the weaker question about superreflexivity. This is a historical statement. For the martingale renorming implications see also Corollaries 4.7 and 4.22 in the notes.

**OpenAI** · [Nontrivial Markov Type Forces Superreflexivity](https://doi.org/10.83295/8u3k-23gp), [preprint](https://github.com/openai/math/blob/main/preprints/Nontrivial-Markov-Type-Forces-Superreflexivity-September-23-2026/paper.pdf), Theorem 1.1 and Lemma 2.3. The first is a statement about existence of some exponent above one. The second permits passage from potential differences to arbitrary odd labels. We include the latter argument in Section 8. Our examples are superreflexive, with different critical exponents.

## Normalizations in Section 8

**MN** · [Mendel and Naor, Definition 1.2](https://arxiv.org/abs/1301.3963v2) and [§7, pp. 46–47, equation (127) and the following definition](https://arxiv.org/pdf/1301.3963v2#page=46). Use $u=1+t$ for their resolvent parameter. Then the coefficient of the edge energy is $u-1=t$, the discrepancy coefficient is one and

$$B_u=\frac1u\sum_{k\ge1}(1-1/u)^kP^k,\qquad G_u=B_u+I/u.$$

Only the off-diagonal entries enter the energy. The linear condition uses the prescribed data $G_u x$ and tests symmetric stochastic matrices reversible with respect to $\pi$. Our proof works for all reversible matrices. The metric condition uses freely chosen auxiliary points and averages the original distances to power $s$ at times $1$ through the integer $t$. The manuscript proves the comparison needed here after (49).

**Ma** · [Ma Yicen, December 2, 2026](https://doi.org/10.5281/zenodo.24750963). See [deposited TeX, abstract, §1, equation (1) and Theorems 1–2](https://zenodo.org/records/24750963/files/ball-markov-duality.tex). With $C_t=G_{1+t}$ and mean time $t>0$, the quadratic type test is $\mathcal E_2(C_t,x)\le (M_2^{\mathrm A})^2t\mathcal E_2(P,x)$. The cotype test is $t\mathcal E_2(P,C_t y)\le (N_2^{\mathrm{lin}})^2\mathcal E_2(C_t,y)$ with no discrepancy term. Both dual comparisons have coefficient one. Extension to nonzero reflexive or dual Banach targets is bounded by the product of those constants when finite. The abstract leaves the quadratic smooth renorming question open. Our discrepancy coefficient concerns a different inequality, with fixed right side in (49).

**Li** · [Siyuan Li, The sharp universal constant in nonlinear Maurey extension, revised December 20, 2026](https://hexagonmath.org/pdf/2612.04589v2#page=2). Section 1.1 spells out the implication from Ma and Ajiev. Theorems 1 and 2 have bounds $S_2(X)K_2(Y)$ and $M_2(M)K_2(Y)$ under the quadratic hypotheses defined in (1)–(2). This source also uses fixed-time estimates in a proof for metric sources. Our application is to $X$ and its dual, including examples without quadratic smooth or convex renormings.

**LiMono** · [Siyuan Li, Monotonicity of Markov type constants, Theorem 1 and Corollary 2, p. 1](https://hexagonmath.org/pdf/2612.05145v1). The theorem treats nondecreasing concave transformations vanishing at zero. Its corollary gives $M_s\le M_p$ for $1\le s<p<\infty$ in the fixed-time convention. Our Section 1 repeats the threshold proof. When $\alpha q<1$, the moment inequality used in Section 8 also follows directly by subadditivity.

## Ordered observations and maximal estimates

**HK** · [Houdré and Kidonakis, arXiv:2610.12950, abstract](https://arxiv.org/abs/2610.12950). This comparison relies on the authors' abstract. It concerns a weakly increasing subsequence, a limiting Brownian functional, matrix representations and a three-letter obstruction. It also mentions countable state spaces. Our quantity is the worst expected length of a strictly increasing subsequence at fixed $n$, with the chain allowed to change with $n$. We use no theorem of HK in the proof.

**Quantile** · [ResearchReplay source, statement at lines 46–54](https://github.com/WillyNilsson/ResearchReplay/blob/8d76e4eac8b63c9545c946353feebb0846ba41ca/banach-geometry/embeddings/source/quantile.tex#L46-L54) and [two first crossings, lines 156–258](https://github.com/WillyNilsson/ResearchReplay/blob/8d76e4eac8b63c9545c946353feebb0846ba41ca/banach-geometry/embeddings/source/quantile.tex#L156-L258). A uniform fixed-quantile bound for endpoint displacement at exponential time yields a maximal estimate. That manuscript uses two first crossings and a penalty on large jump costs. Lemma 7 here proves the needed version directly for general input costs and the two moments $p$ and $2p$. The project draft documents provenance. The proof does not depend on assuming that draft is correct.

The full bibliography is in [references.bib](references.bib). The checks concern the stated mathematical comparisons. No source index can by itself establish that an idea has no earlier appearance.
