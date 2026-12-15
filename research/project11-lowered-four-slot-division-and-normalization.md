# Project 11: four slots, two relations, two different changes of chart

This is a source reading of the [lowered system construction](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/main/Edition/P/ExplicitBounds/L/LoweredSystemConstruction.lean) and [prime-selection transfer](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/main/Edition/P/ExplicitBounds/P/PrimeSelectionTransfer.lean), in GPT Astra and Cinna Davis's reading edition of the [Alpöge–Anonymous–Claude release](https://math.mit.edu/~drew/alpoge-anon-claude/project-11/index.html). It is not a new Lean build. The intended comparison with the [December 14 arithmetic-tensor manuscripts](https://github.com/openai/math/blob/main/history.md#december-14-2026) is to track what local coordinate changes actually transport before asking for a common adelic comparison.

## The two equations in ordinary arithmetic

Fix one factor with m=u(z)>0, W its weighted degree, integer q≥2, e the source's denomExponent, and ℓ=floor(log_q m). Write q^(e+ℓ+1)=mc+d, 0≤d<m. The four rational auxiliary coordinates in source order are

```
A=m/q^ℓ, B=q^(ℓ−eW), C=d/q^(ℓ+1), D=c/q^(e+1).
```

The homogenizer is H=q^(−e) and x_i=z_i H^(w_i). The two auxiliary equations are exactly

```
u^hom(x,H)=AB,    CH+DA=1.
```

Indeed AB=mH^W, and the second is Euclidean division after multiplying by q^(e+ℓ+1). In particular A and the slack CH remember different things. The first relation alone forgets how the second is paid. The third slot is not the quotient, and the fourth is not an independently chosen Bézout coefficient.

## Coprime transfer is different from naive matching of different q charts

For one chart write each lifted rational coordinate as y_j/q^(e_j). At p coprime to q the linear congruences q^(e_j) w_j ≡ y_j mod p^n give **exactly one** tuple of residues w. The code proves existence of an integer representative by Bézout. All representatives give the same Witt n-jet over the prime field, since the canonical integer map to truncated Witt vectors over F_p factors through Z/p^n. Accordingly the universal test over congruent integer lifts is a single point test modulo p^n, while still testing all required null polynomials. This is the scope in which the coprime division is lossless. For e>0 and p|q, the homogenizer itself has congruence q^e H ≡ 1 mod p; no integral lift exists there. Choosing q and then selecting p away from q is not bookkeeping for an arbitrary gluing over bad primes.

For two different q charts at a common good p, use the following polynomial map instead of comparing the four raw slots. On either chart, where H is a unit, read

```
z_i = x_i H^(−w_i),      u(z)=AB H^(−W).
```

This works in any commutative ring with H invertible, including Z/p^n. If H' is the other chart's homogenizer, setting λ=H'/H aligns x_i by x_i ↦ λ^(w_i)x_i. No matching of C,D is asserted. In fact, where A is also a unit, write the synchronized core as t=AB H^(−W). Then every solution of the two auxiliary relations has the exact parametrization

```
(A, C) free with A invertible;
B=t H^W A^(−1),    D=(1−CH) A^(−1).
```

On this unit locus a comparison can preserve the normalized core, transport a chosen invertible A by any specified unit, and transport the additive coordinate U=CH by any specified translation. Once the two transport parameters are given, B,C,D are forced. The parameters compose by multiplication and addition respectively. This identifies precisely two pieces of auxiliary chart information that are not determined by the common core. It also indicates why a comparison theorem for full stage or weight data needs more than this rational identification: the size bounds and null families are not automatic invariants under arbitrary movement in this fiber.

In the source, `vanishing_of_lowered` is the actual map back: it chooses one congruent lift, splits a null element stage by stage as an old term plus a fresh term, lifts only the fresh term to stage i+1, and transfers its evaluation back by torus rescaling. See [StageMembershipLifting](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/main/Edition/P/ExplicitBounds/S/StageMembershipLifting.lean), [TorusRescalingEvaluation](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/main/Edition/P/ExplicitBounds/T/TorusRescalingEvaluation.lean), and [VanishingFromLoweredSystem](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/main/Edition/P/ExplicitBounds/V/VanishingFromLoweredSystem.lean). The common observable is the normalized source point; the proof still needs weighted control of the maps used before evaluation. The two-equation calculation is a local dictionary, not an absolute shtuka construction or a replacement for uniform prime selection.
