# Positive-offset cooling has a fixed order in the rank-one endpoint model

[Hadamard's positive-offset transfer](https://github.com/eliottcassidy2000/math/blob/01e0181995eb77b0ea74d958b4f99ceb5c01f708/research/hadamard-gilbreath-joint-markov-positive-offsets.md) shows a nonmonotone comparison of offsets 0,1,2 for a general strictly positive joint Markov source. That phenomenon **cannot occur in the rank-one endpoint block**, even with arbitrary, different entrance and exit biases. In that subclass the safe constants at 0,1,2 either decrease toward the fair-packet constant or increase toward it; the sign is one exact product of the two centered boundary biases. Large power-of-two offsets in turn have an explicit, generally **nonfair** limit, in contrast to [washout along offsets with many nonzero bits](https://github.com/eliottcassidy2000/math/blob/889ae18d6d9152df3696e7a98d9082e0cadd1ca6/research/euler-gilbreath-markov-positive-offset-washout.md).

## Two boundary scalars price all three comparisons

Use ρ,C,R_c from the transfer theorem, and set G_c=R_c/C, F=1/(2−ρ). Express the two labels as ±1, and let s,x,y be the means of the conditioned interior label, entrance label and exit label. Rank one makes the interior labels iid, independent of the two marked ends in the limiting run. Put

    p=(1+s²)/2, q=1−p, Dp=1−ρp, Dq=1−ρq,
    a=(1+sx)/2, b=(1+sy)/2,
    Δ=((2−ρ)x+ρs)((2−ρ)y+ρs).

Then the exact formulas are

    G₀−F = Δ/[4(2−ρ)Dp],
    G₁−F = s² Δ/[4(2−ρ)Dp Dq],
    G₂−F = s² Dp Δ/[4(2−ρ)Dq(1−ρ²pq)].

In particular the successive magnitude ratios, when defined, are s²/Dq<1 and Dp²/(1−ρ²pq)<1. Thus strict nonmonotonicity among 0,1,2 detects dependence in the conditioned *interior* beyond rank one; mere mismatched endpoints can reverse the direction of the monotone order but not create the zigzag. In the reversible rank-one case x=y, hence Δ≥0. Fair interior labels (s=0) give G₁=G₂=F even when G₀ differs. The centered point −ρs/(2−ρ) is exactly the entrance/exit equality threshold in the [reversibility calculation](https://github.com/eliottcassidy2000/math/blob/c1ba5a4e2d792df5e6ad7675714e15dbacbff2ae/research/gilbreath-cooling-reversibility-exact-mismatch-threshold.md).

## Proof by reading the mismatch word

At offset zero a single output is safe with probability e=(1+xy)/2. For j≥2 available windows the first and last mismatch bits have zero probabilities a,b, and the j−2 internal mismatches have common zero probability p. The pairs are disjoint, so G₀=e+ρab/Dp.

At offset one the mismatch block of length j+1 must be constant. Its safe probability is ab p^(j−1)+(1−a)(1−b)q^(j−1). Thus G₁=ab/Dp+(1−a)(1−b)/Dq.

At offset two the mismatch block of length j+2 is constant separately on its two parity progressions. For j=2k, k≥1, the two boundary labels lie on different paths, giving
`[a p^k+(1−a)q^k][b p^k+(1−b)q^k]`.
For j=2k+1, k≥0, they lie on the same path, giving
`[ab p^k+(1−a)(1−b)q^k](p^(k+1)+q^(k+1))`.
Each term in the run sum has weight ρ^(j−1). Summing the three geometric ratios ρ²p², ρ²pq, ρ²q² yields

    G₂ = ab p/Dp + (1−a)(1−b) q/Dq
         + [ab q+(1−a)(1−b)p+ρpq(a(1−b)+(1−a)b)]/(1−ρ²pq).

Substituting a,b,p and e gives the three factorizations. These apply to safe constants at the same rare-event scaling, not a comparison of unequal run rates.

## Positive offsets that are powers of two

Let c=2^h grow, taking the positive-offset limit at each fixed c first. For any j≤c, the rank-one mismatch block has length c+j, and its c-th difference imposes exactly j disjoint pair equalities at spacing c. For j=1 the two boundary mismatches are paired to each other. For j≥2 they are in different pairs, each touching an internal mismatch. Thus the limiting safe law as c grows is exactly the offset-zero formula with effective interior mean s² and boundary means sx,sy. If p'=(1+s⁴)/2, this reads

    lim_(h→∞) G_(2^h) − F = s² Δ/[4(2−ρ)(1−ρp')].

The absolute error is bounded by ρ^c/(1−ρ): only j>c differs from the stated pair formula and each of those probabilities is in [0,1]. This yields a second subsequence of positive offsets whose fair-packet error generally does not vanish. It does not contradict the many-one-bits washout hypothesis, since all these c have one bit.

Archive connections: [the Lucas subset panel](https://github.com/eliottcassidy2000/math/blob/05a3f4ce74358558a1f06d19161e09db1a04e1b5/research/euler-rule30-wing-pascal-panel-exact-overlap.md) keeps the matched time indices; [the rank-one current normalization](https://github.com/eliottcassidy2000/math/blob/c1ba5a4e2d792df5e6ad7675714e15dbacbff2ae/research/gilbreath-cooling-reversibility-exact-mismatch-threshold.md) separates the two biased boundary laws; [dyadic and ternary marked barriers](https://github.com/eliottcassidy2000/math/blob/51756038056b69ff9fe603df4976a88d392824a8/research/collatz-two-ended-moving-barrier-removes-loglog.md) delimit the portion of a path affected by its two ends. This is a random-tape control calculation, not a model for actual prime gaps.
