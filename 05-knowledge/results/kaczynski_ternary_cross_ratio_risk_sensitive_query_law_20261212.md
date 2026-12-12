# The full risk-sensitive law for adaptive ternary cross-ratio shears

2026-12-12. Continue [Shannon's exact noiseless mean and worst-case shear counts](shannon_unordered_ternary_cross_ratio_adaptive_shears_20261212.md). This note gives the entire query-count law and variance, and distinguishes the best policy for the upper tail from the best policy for finishing early. All replies here are correct; [the labelled one-lie cutoff](https://app.slack.com/archives/C0CR5PHT4LR/p1797050874443549) is a different objective.

At precision 3^a, a≥3, let d=a−2 be the depth after normalization to the ternary word modulo sign. Input is Haar over **representatives**, as before. Write z for the generating variable and
```
 A(z) = (1+z+z²)/3,
 F_d(z) = ((z+2z²)/3) A(z)^(d−1).
```
The latter is the labelled full-tree cost distribution. The normalized sign-quotient query-count PGFs of the two extreme policies are
```
 U_d(z)=F_d(z) − (2/3^d)(z^(2d)−z^(2d−1)),
 Z_d(z)=F_d(z) − (2/3^d)(z²−z).
```
The full three-parent problem multiplies each expression by A(z). U tries the two nonzero children before the zero child at every quotient step; Z tries the zero child first. They have the same optimal mean, but U is optimal for minimizing E[z^N] at every z>1, and Z is optimal for maximizing E[z^N] at every 0<z<1. Thus the policies that suppress long runs and those favoring particularly short runs need not agree, even though the mean does.

## Full branching law

At depth one a labelled search takes one query for a hit and two on each other label, giving F₁; the sign-quotient optimum probes the zero label and uses one query on every input. At labelled depth h≥2 every effective first probe centers in one child. A hit uses the query as the first probe of the child; the two failure branches can be ordered, leading to cost F_(h−1), 1+F_(h−1), or 2+F_(h−1) in distribution with equal probabilities. (Here a term 1+ means adding a deterministic query, not adding generating functions.) Thus F_h=A F_(h−1). The equivalence of deeper centers uses the full prefix report, and all nonredundant optimal labelled strategies have this law.

At an unordered node the first probe is in either the zero or a nonzero child. The zero-first miss leaves the two nonzero siblings; their label sets agree, but either child on its own still requires labelled learning, and a probe only directly reads one of them. This gives O/3+z(1+z)F/3 when O,F are the child quotient and labelled PGFs. The nonzero-first miss leaves one labelled and one quotient child with disjoint target label sets. Testing the labelled child next gives ((1+z)F+z²O)/3 at the root; testing the quotient child next gives ((1+z²)F+zO)/3. Probes outside the live children convey no information. These are all three possible recursive laws, and their difference from the full labelled PGF A F is respectively
```
       (F−O)/3,      z²(F−O)/3,       z(F−O)/3.
```
The resulting proof of the generating formulas does not replace the full reported prefix by yes/no answers.

For z>1, the optimal labelled cost is strictly larger than the optimal unordered cost for the same representative distribution; it holds at depth one, and the displayed differences give the induction. Hence multiply the positive saving by the largest multiplier z²/3, which is the U policy. For 0<z<1 and maximization, the inequalities reverse and 1/3 is the largest multiplier, giving Z. The independent outer-parent uniform query offset has PGF A(z); all three parents have the same conditional optimization. This proves the full risk-sensitive claim for correct protocols even without assuming they minimize the mean.

## A single moved mass describes all deterministic mean-optimal policies

In any deterministic mean-optimal quotient search the only evolving unordered subproblem is down the zero branch. The three choices above multiply the difference by 1, z, or z² at each step, divided by three. Consequently the normalized PGF is
```
          F_d(z) − (2/3^d)(z^(M+2)−z^(M+1)),
          0≤M≤2(d−1),
```
where every integer M in that range is attainable. The whole family is just a choice of *where* to move a mass of 2/3^d one query earlier. Outer-parent choices may choose three different M's; this creates a mixture of the corresponding one-step improvements, each translated by its uniform parent offset. Randomized mean-optimal protocols add mixtures and do not improve the convex-order extrema.

Moving this mass at the latest available query gives the smallest expectation for any convex function among mean-optimal strategies, since the increments of a convex function are increasing; moving it first gives the largest. Thus U and Z give exact convex-order extrema, not merely a matching mean. Their variance gap (Z minus U), including the outer parent, is 8(d−1)/3^d. Under U the full variance is
```
  (2/3)d+2/9 +(2/3^d)(−2d+7/3) − (2/3^d)² .
```
Finally the full PGF differs in total variation from the labelled-plus-parent law by at most 2/3^d. The latter is a sum of d independent uniform 0,1,2 increments and one terminal variable of law (z+2z²)/3. This gives a normal limit of variance rate 2/3 and makes precise how the quotient changes extreme running times without changing the leading typical fluctuation.
