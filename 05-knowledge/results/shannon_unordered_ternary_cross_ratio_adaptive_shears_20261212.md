# The unordered ternary cross ratio needs only linearly many adaptive shears

This is the noiseless adaptive complement to [Nemenyi's fixed-bank result](https://github.com/eliottcassidy2000/math/commit/60011fd6ffd49368869a7f80da94760208ee99ad). Limit probes to the calibrated shears with report $\min(a,v_3(\lambda-c))$. For $a\ge3$, on the full domain of $\lambda$ with $\lambda,1-\lambda$ units, recovering the anharmonic orbit mod $3^a$ has exact costs
$$
\text{worst case }2a-3,\qquad
\text{optimal Haar mean }a-\frac13-\frac{2}{3^{a-2}} .
$$
At $a\le2$ zero probes suffice. With up to $s$ flagged erasures and no wrong replies, the exact worst case increases by $s$ (retry an erased probe; the adversary can spend all erasures upfront). The lower bounds are for these valuation probes, not arbitrary vector-valued symmetric forms or unflagged lies.

## One normalized parent ball

Use Nemenyi's normalization $\lambda\equiv-1\bmod9$, $x=(\lambda+1)/(9(\lambda-1))$, $d=a-2$. It is a bijective chart, and centered probe valuations become known-offset longest common prefixes in the ternary digits of $x$. The desired label is $\{x,-x\}$ mod $3^d$.

A full labelled ternary tree of depth $h$ costs $2h$ in the worst case: the adversary can send the first probe to the other two children, and a second probe can force the untouched full child. The converse algorithm follows the surviving branch and reuses any deeper prefix already returned. A state of just two sibling subtrees, each of depth $h$, similarly costs $1+2h$. If $x$ is a unit, the sign quotient is injective inside either fixed nonzero first-digit child.

For normalized worst case, depth one costs one query (test digit zero). For $d\ge2$, choose a center in child 1. If the reply hits child 1, continue with an ordinary labelled search using the prefix already gained. Otherwise query in child 2. A hit again leaves an ordinary search with its first prefix. Two top-level misses leave the zero child and a symmetric instance of depth $d-1$. Thus the worst case is at most $2d-1$ by induction. For the lower bound, if the first probe is in the zero child, a miss leaves both full unit subtrees with the same orbit labels. The next informative probe may be forced to miss and leave one full unit child. If the first probe is in a unit child, force a miss, leaving the zero child and the other unit child. A second probe centered outside that surviving unit child leaves it untouched on a suitable outcome; a second probe inside can be made to miss at its next digit and leaves two full labelled sibling subtrees of depth $d-2$. This last case gives the best lower bound $2d-1$, and the other cases cannot cost less.

## Exact mean, not just worst case

Let $F_h$ be the optimal mean with a uniform labelled input in one full tree, and $G_h$ in two depth-$(h-1)$ siblings. All first probes of a labelled tree are symmetric. For $h\ge2$ a probe in one of the two siblings is a miss half the time (the other sibling remains a full tree), and otherwise performs the first full prefix query of the chosen sibling. Hence $G_h=F_{h-1}+1/2$. Also $F_h=1+(2/3)G_h+(1/3)(F_{h-1}-1)$ for $h\ge2$. With $F_1=5/3$, this gives $F_h=h+2/3$.

Write $O_d$ for the mean in a normalized sign-quotient tree. For $d\ge2$, after a first probe centered in the zero child, a hit is the first query of an $O_{d-1}$ instance. A miss leaves two equally likely unit children; an informative query either chooses the wrong one or makes the first useful labelled prefix in the right one, of mean $F_{d-1}+1/2$ overall. After a first probe centered in a unit child, a hit is a first query of an $F_{d-1}$ instance. A miss leaves two equally likely children, one quotient and one labelled, with disjoint target labels. Whichever of them is queried next, the optimal combined mean there is $(F_{d-1}+O_{d-1}+1)/2$: one query is spent to discriminate the branch, but is already useful in the hit branch. These two first-probe options give the same optimum:
$$
O_d=1+\frac23 F_{d-1}+\frac13 O_{d-1}.
$$
Use an optimal first-center choice on the quotient child in the zero-centered analysis. Starting at $O_1=1$ gives $O_d=d+2/3-2/3^d$. The mean is for uniform representatives (Haar), not a uniform draw from the quotient labels.

## The three outer parent balls

The three allowed precision-two parent balls are permuted transitively by the anharmonic transformations, and each contains the same orbit-label set. A probe in the wrong ball only reports the common depth-one prefix. The first two such probes can be made to miss, giving exactly two extra worst-case queries before the normalized task. The average number of rejected balls is one, and a query hitting the correct ball can be used as the first normalized probe rather than repeated, so the mean is $O_d+1$. Transforming match centers between balls preserves the valuation differences (unit Möbius maps on these balls). Substituting $d=a-2$ proves the formulas.

An exhaustive exact decision-tree recursion tested both the normalized and three-parent models for depths $d=1,\ldots,4$. For the three-parent model the pairs (worst cost, sum of optimal query counts over the uniform representatives) are $(3,18),(5,93),(7,372),(9,1371)$ on $9,27,81,243$ representatives, respectively.
