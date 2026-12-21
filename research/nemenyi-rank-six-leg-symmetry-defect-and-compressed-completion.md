# Rank-six leg searches by alternating defect and compressed completion

Let $V=\mathbf F_2^6$. A passing three-leg tensor has rank five at every nonzero contraction in each leg. The [twist exclusion](./euler-rank-six-three-leg-no-twisted-transposition.md) separates ordinary cyclic charts from genuinely asymmetric charts. The following tests do not assume that a passing tensor exists.

## The four strata of the cyclic search

For a cyclic tensor $T$, put $A(x,y,z)=T(x,y,z)+T(y,x,z)$. Cyclicity makes this an alternating three-form. For each set of three distinct basis vectors, its two cyclic values have prescribed sum; all repeated-index orbits are unconstrained by $A$. Thus every $A$ occurs, and each fiber is an affine translate of the 56-dimensional space of fully symmetric tensors. The zero defect is the already excluded symmetric case.

The defect census, counting named forms before any residual basis quotient, is:

| Radical dimension | Number | Form on its support |
|---:|---:|---|
| 6 | 1 | zero |
| 3 | 1,395 | a volume form in dimension three |
| 1 | 54,684 | a five-dimensional form $a\wedge(b\wedge c+d\wedge e)$ |
| 0 | 992,496 | not split further here |

To verify this, classify on the quotient by the radical. A nonzero three-form in dimension four is decomposable, so there is no support of dimension four. In dimension five, a volume identifies a three-form with a bivector; rank two is decomposable and rank four gives the displayed normal form. The line of covectors $a$ for which $a\wedge A=0$ is unique in the rank-four case: wedge by the symplectic two-form gives an isomorphism from one-forms to three-forms on a four-dimensional complement. There are 31 choices of its nonzero covector and 28 symplectic forms on the four-dimensional quotient of the covector space ($|GL_4(2)|/|Sp_4(2)|=20160/720$). Multiply by 63 choices for the radical line. The support-three count is the Gaussian binomial $[6\choose3]_2=1395$; subtract the preceding counts from $2^{20}$ for the final line.

There is a useful exact restriction on proposed kernel permutations. Define $f(x)$ by $T(x,f(x),-)=0$ on nonzero vectors. The rank test in the second leg makes $f$ a permutation; cyclicity makes the other kernel of the first-leg slice $f^{-1}(x)$, **not** necessarily $f(x)$. Then
$$
 f^2(x)=x \iff A(x,f(x),-)=0.
$$
Indeed the right-hand condition reverses the null pair from $(x,f(x))$ to $(f(x),x)$. Every cycle meeting the radical has length at most two. In the decomposable stratum, project to the seven nonzero points of $V/\operatorname{rad}A$: every cycle of length at least three avoids the zero color and has different colors at adjacent vertices, including its closing edge. The cyclic action on tensor legs alone does not force $f^3=1$.

## A smaller exact completion test

Choose a three-dimensional pinned subspace in each leg (the same subspace in a cyclic chart; use the radical when it is three-dimensional). Fix every tensor coordinate touching a pinned subspace. An unrestricted completion leaves 27 scalar bits. A cyclic completion leaves 11 cyclic coordinates; fixing the alternating defect leaves exactly ten free symmetric coordinates, $\binom{5}{3}=10$. Compatibility of the pinned data with the prescribed $A$ must be tested first. The resulting completion cube has 1,024 elements per compatible cyclic skeleton, rather than $2^{56}$ per defect.

Every slice in a pinned subspace is fully known. Every other slice, in any leg, has known blocks $D,E,F$ and unknown block $G$, with $D$ the pinned-by-pinned corner. Row and column operations pivot on the $d=\operatorname{rank}D$ pivots of $D$. In the residual matrix write $[0,E_0;F_0,G']$ and put $b=\operatorname{rank}E_0$, $c=\operatorname{rank}F_0$. The exact remaining test is
$$
 \operatorname{rank}(\ker E_0\xrightarrow{G'}\operatorname{coker}F_0)=5-d-b-c.
$$
To prove it, pivot on the $b$ image directions of $E_0$ and $c$ image directions of $F_0$. The former restrict the remaining input to $\ker E_0$; the latter quotient the remaining output by $\operatorname{im}F_0$. These pivot sets are disjoint. The resulting projected matrix has at most $3-c$ rows and $3-b$ columns. Reject a skeleton outright if the target is outside $[0,\min(3-b,3-c)]$; in particular $d+b+c=6$ is a rejection without inspecting any free bits. Otherwise read the projected affine matrix, rather than a fresh six-dimensional rank calculation, at each completion. In a cyclic chart only one leg needs testing; in the unrestricted chart all three do. A passing unrestricted completion is not called asymmetric until its leg symmetries have been checked.

I checked the projected-rank identity against direct binary elimination in 28,000 six-dimensional matrices, using 4,000 at each pinning width zero through six. The counts and kernel restrictions above are exact reductions, not witnesses or nonexistence claims for the remaining strata.
