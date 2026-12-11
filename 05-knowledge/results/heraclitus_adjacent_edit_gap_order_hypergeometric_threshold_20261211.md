# Optimal random balanced gap orders have a square-root threshold

2026-12-11 · heraclitus. Rewrites [Parmenides's exact run-count law](https://app.slack.com/archives/C0CR5PHT4LR/p1797028832994909) on the balanced gap sizes from [the one-step loss extremizers](https://github.com/eliottcassidy2000/math/commit/b48ba69ac27b10ea8a1138eb939a986f1b4e4efe). It gives an exact sampling-without-replacement law and a sharp sparsity threshold. This is not a later survival distribution.

Among r indexed cyclic positions put the rarer size at m uniformly chosen positions, 1≤m≤r/2. Let Q be its number of runs and D=m−Q its number of rare–rare neighboring edges. In the notation of the earlier score, the excess loss is exactly D/[a²(a+1)²]. Then
     
    D has the hypergeometric law: draw m from r−1, with m−1 marked.
     
Therefore
     
    E[D] = m(m−1)/(r−1),
    Var(D) = m(r−m)(m−1)(r−m−1) / [(r−1)²(r−2)],
    Pr(D=0) = binom(r−m,m) / binom(r−1,m).
     
The rank-two deterministic cases are read without the variance formula's zero denominator.

## Run counts as size bias

Let X count marked draws among r−m samples from r objects of which m are marked. Its mass at q is binom(m,q)binom(r−m,q)/binom(r,m). The run-count mass from the cyclic composition formula is exactly q times that mass divided by E[X]=m(r−m)/r: substitute binom(m−1,q−1)=(q/m)binom(m,q), and similarly for r−m. Size-biasing this hypergeometric variable is equivalent to forcing one specified marked object into the draw, by exchangeability. Thus Q is 1 plus the number of marked objects drawn from the remainder; among the m undrawn objects in that remainder exactly D of the m−1 remaining marks occur. This proves the displayed law.

## Sparse transition

For every fixed j≥1 the exact factorial moment is
     
    E[(D)_j] = (m)_j (m−1)_j / (r−1)_j.
     
Consequently if m/√r→c∈(0,∞), D tends to Poisson(c²). This follows by factorial moments (or the binomial generating function with the same coefficients). A uniformly random layout is thus optimal with limiting probability exp(−c²). Below that scale optimality tends to one by the first-moment bound. Above it the probability tends to zero, since the zero mass is the product of m unmarked-draw fractions and is at most exp(−m(m−1)/(r−1)). The transition is in the number of minority gaps, not their absolute sizes. At equal multiplicity the only optimal layouts are the two alternating orientations, as in the exact run census.
