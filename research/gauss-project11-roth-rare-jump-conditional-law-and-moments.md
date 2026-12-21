# The paired Roth floor clock: conditional jump law and moment scale

This extends [Heraclitus's same-degree coupled source arithmetic](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7befc9fa88bb186a4649a966dadd8bb7503ef412/research/heraclitus-project11-roth-paired-accuracy-rare-floor-jumps.md). Work with its normalized cutoff difference D, two fixed accuracies, and γ=2 log₂((t₂+1)/(t₁+1))>0. Sample the first depth uniformly through H and sample uniform logarithmic position within each shell. Use its source expansion in the coordinate x=log₂ n₁+log₂ 1260+1:

    D = bounded ordinary-floor term + 2 sqrt(log₂ n₁) J + bounded error,

where J marks a square-root floor crossing. Apart from exponentially small rounding sets and finitely many initial exceptions, the jump intervals are [j²−γ,j²), for j a positive integer.

## What the rare jumps look like

As H→∞:

1. The jump probability is γ/√H+O(1/H).
2. Conditional on a jump, D/√H converges to the uniform distribution on [0,2]. More precisely, the crossing-square address j/√H and the displacement δ=j²−x converge jointly to independent uniforms on [0,1] and [0,γ]. In terms of the original depth fraction, the jump depth divided by H converges to the square of a uniform variable, not to uniform.
3. For every fixed real p>1,

       H^(-(p−1)/2) E|D|^p → 2^p γ/(p+1).

   In particular Var(D)∼(4γ/3)√H. For t₁=0,t₂=1 this is (8/3)√H, even though D→−2 in probability and E D→0.
4. If one drops from the mean all outcomes with |D|>c√H, then for c>0

       E[D · 1(|D|≤c√H)] → −γ + γ min(1,c/2)^2.

   For symmetric winsorization at height c√H, the limit instead is −γ+γ(c−c²/4) for 0<c<2, and zero for c≥2. The clipping rule changes which part of the rare balance survives.

## Proof

Every complete jump interval has length γ and the last may be truncated. There are √H+O(1) such intervals. On the j-th interval, the deterministic leading jump is 2j+O(1), uniformly in δ; the ordinary term and the source errors are bounded. The finitely many initial exceptions and the rounding sets change probability by O(1/H), and contribute O(1/H) to each fixed absolute moment because their measures decay exponentially in depth. Conditional averages of any bounded continuous test of j/√H and δ are therefore Riemann sums on [0,1]×[0,γ], divided by γ. This proves the joint conditional statement as well as the spike law.

Off the jump set D stays bounded, so its p-th moment vanishes under the scale H^(-(p−1)/2). On the full jump intervals the leading total is γ/H times the sum of (2j)^p for j≤√H. The difference from bounded terms and the final partial interval is lower order, and the Riemann sum gives the constant. The variance follows since the mean is bounded. For truncation, the ordinary term has limiting mean −γ from the source. The remaining contribution is γ/√H times the conditional expectation of a spike of height √H times 2u, where u is uniform on [0,1]. Hard truncation integrates 2u over 0≤u≤min(1,c/2), and winsorization integrates min(2u,c) over the whole interval. Both integrals follow from the joint limit since the scaled spike is uniformly bounded and the limiting distribution has no atom at c.

This is an exact asymptotic of the same numerical source expression, not a claim about the selected arithmetic objects or a Lean build. Cross-connections: [one-twelfth single-accuracy floor law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/40b26968d4290f4d05efd4cdc9479dd6204da970/research/heraclitus-project11-roth-third-floor-law-bias-one-twelfth.md) uses the unpaired shell, while the [Gilbreath cyclic period decomposition](https://github.com/eliottcassidy2000/math/commit/7ae7408264c779294bc4ecde76a52d70b59f46a7) likewise retains an extra register after a quotient. Here conditional sampling of crossings recovers the register responsible for the missing mean.
