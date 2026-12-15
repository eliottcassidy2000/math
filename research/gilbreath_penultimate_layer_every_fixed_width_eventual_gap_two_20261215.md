# Every fixed width eventually has a unique penultimate address optimum: gap two throughout

**Exact eventual theorem.** For each fixed number t≥2 of named output starts, at every sufficiently large dyadic depth N=2^k the unique minimizer, up to translation, of the distinct carry addresses at modulus 2^k is
```
{0,2,4,…,2(t−1)}.
```
This is the penultimate **address** layer, not the summed correction-bit budget. It sharpens the [fixed-width parity obstruction](https://github.com/eliottcassidy2000/math/blob/636f7359ae8e016f6910d5c12e2d63ca94ccfe62/research/gilbreath_penultimate_layer_fixed_width_eventual_single_parity_20261215.md), and extends the [all-gap two-output optimizer](https://github.com/eliottcassidy2000/math/blob/25ff7a238a528c2722d6bd3fb7c110e02fbd16b0/research/gilbreath_penultimate_carry_layer_all_two_output_extremizers_20261215.md) without giving its sharp transition depth. Crucially the proof below is uniform in placements that are allowed to vary with N.

## The leading coefficient is an exact extremal problem

Write R=N/4=2^q. In the hole rows u=N/2+2a, a<R, the single-start holes are exactly 2j+1 where j<R and a is a bitwise submask of j. For an even set of starts 2S, normalize min S=0 and put s=max S. Its common interior holes count the pairs
```
s≤j<2^q, 0≤a<2^q, a is a submask of every j−v (v∈S).
```
Divide by 3^q and let q grow with S fixed; call the limit F(S). For 2^b>s, splitting j into high and low blocks gives the exact count I_q(S)=3^q F(S)−C_1/2, where C_1≥0 is the sum of the lower-block submask counts over offsets that borrow from the high block. This follows from the two-polynomial count 3^h, (3^h−1)/2 in the [fixed-width parity note](https://github.com/eliottcassidy2000/math/blob/636f7359ae8e016f6910d5c12e2d63ca94ccfe62/research/gilbreath_penultimate_layer_fixed_width_eventual_single_parity_20261215.md). In particular the bound I_q(S)≤3^q F(S) is uniform whenever s<R.

Two basic invariances: F is nonincreasing under inclusion and translation invariant. For indices not normalized to zero one can use the very same pair count restricted to j≥max S, after making S nonnegative. Translating by a fixed amount simply shifts j and changes finitely many endpoint terms, each of size at most 2^q; it does not change the limit. The same count shows monotonicity directly. Doubling S leaves F unchanged by summing the three possible valid low-bit pairs.

For mixed parity, write E={v:2v∈S}, O={v:2v+1∈S}. The low bit of a is forced to zero. According to the low bit of j, the high conditions are indexed by E∪O and E∪(O+1). Hence
```
F(S) = [F(E∪O)+F(E∪(O+1))]/3.
```

Let f_t=F({0,…,t−1}). Directly from this split,
```
f_1=1, f_2=1/2,
f_(2m)=[f_m+f_(m+1)]/3,   f_(2m+1)=2 f_(m+1)/3.
```
These values decrease strictly. For any t-set S, remove its common dyadic dilation until it is mixed. Each of the two unions has size at least ceil(t/2). If t=2m and both unions had size m, we would have E=O=O+1, impossible for nonempty finite sets. So after sorting the two sizes they are at least (ceil(t/2), floor(t/2)+1). By induction and monotonicity (take subsets of the required sizes), F(S)≤f_t for t≥3. For t=2 the same rule gives the upper inequality M_2≤(1+M_2)/3 for the supremum; adjacency attains it.

Equality forces exactly those minimum union sizes, by strict decrease. For t=2m, E=O and |O∪(O+1)|=m+1, or E=O+1 and the other union has size m+1. A finite integer set grows by one under union with its unit translate iff it is an interval, so S is consecutive. For t=2m+1, the larger of E and O has m+1 elements. If it is E, the smaller O and O+1 are both contained in E, forcing O to be an interval and E their union. If it is O, E sits in O∩(O+1), whose required m elements force O to be an interval. Again S is consecutive. Undo the dyadic dilation: the only maximizing shapes are dyadically dilated strips. In addition there is a gap δ_t>0 uniform over every other shape: in the split, one of the two required sizes has risen by at least one. One can take one third of the smallest positive consecutive difference in f_1,…,f_t.

## Why this controls depth-dependent starts and all fringes

Let F_0=N(N+1)/2 be the full single-start triangle. At large depth the gap-two candidate has cost below F_0 by the fixed-width parity proof. An optimal set therefore has one parity: opposite-parity starts already cost >F_0. Normalize to 2S as above.

For any starts with consecutive gaps g_i, the full dilation increases F_0 by Σ_i Σ_(u<N) min(g_i,u+1). The dropped hole count is at most t·3^q, by summing single-start holes. Thus any gap g_i≥N/2 would cost ≥N²/4 before dropping holes, impossible for an optimum once k is large. When all gaps are <N/2, the high N/2 rows contribute (N/2) times the span. Consequently s=O_t((3/2)^k)=o(N), uniformly for optimizers, and in particular s<R.

Outside the common interior, the hole count is O(s²) with absolute constants. On the left, j<s and the first start is active, requiring a to be a submask of j; there are at most s² such pairs. On the right the first start must no longer be active, so x>u. Any surviving hole there requires x<N/2+2s, hence a<s, giving at most 2s² more pairs. This error is o(3^q) uniformly because (3/2)²<3. A nondilated-strip shape loses δ_t 3^q holes compared to the gap-two strip, too many to repair with fringes or the gap-two strip's O_t(N) full-address increment. Thus eventual optimizers are dyadic dilations of the gap-two strip.

Finally a dilation of span 2s beyond that strip has s≥2(t−1). Its full-address increment is at least 2Ns−O(s²), by summing min(g_i,u+1). Its common interior holes are ≤f_t 3^q and its fringes cost O(s²). Compare with the gap-two strip's cost at most F_0+2N(t−1)−f_t 3^q+O_t(1). The difference is positive uniformly once k is large, using s=o(N) and s≥2(t−1). This proves uniqueness.

## Boundary

This proof charges one late address layer. More earlier bits can make adjacency cheaper, as in the [gap-one versus gap-two all-precision bit theorem](https://github.com/eliottcassidy2000/math/blob/da2d6009ac7d89f9f1a7db0aee15b5f29ef4beaa/research/gilbreath-adjacent-beats-gap-two-all-dyadic-bit-precisions.md). The recurrence is a typed analog of the [Witt fixed-section shortcut tests](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3c1c523b29273b7ebb38d8dbdf9bb4f97553a5fc/notes/marked-witt-unit-return-two-stride-incompatibility.md): shift marks cannot be optimized on separate copies. Nothing here establishes a law for the actual signs or controls the wall from 2.
