# Four missing singleton blocks first permit quartic cancellation at width 128

Use the [minimum-price stencil classification](https://github.com/eliottcassidy2000/math/blob/8e9a090d3c2072c59a59bc016ef8cc3842ce5eb9/research/gilbreath-minimum-sign-quadratic-cubic-probe-transition.md). At dyadic width P, write L=P/4 for the number of four-source blocks and b=P/8 for the number of consecutive pairs of blocks. Consider rank exactly L−4: four blocks have no surviving singleton edit. **A minimum-price reference with this rank can kill all quartic probes exactly when P≥128** (for applicable widths P≥16). This supplies an analytic explanation of the rank-12 obstruction at width 64 and the exact first width beyond that census.

Write the probe quotient as (1+z)Σ_Z a_t z^(4t)+(1−z)Σ_O s_t z^(4t), where Z is the four missing blocks. A complete positive pair has opposite signs and hence contributes zero to the signed sum on O. To kill the quadratic and cubic, one needs Σ_Z a_t=0 and 8Σ_Z t a_t=Σ_O s_t. The right side has magnitude at most four, since only mixed pairs contribute. Thus both sides must be zero. The two positive indices and the two negative indices in Z have equal sum. On sorting Z as a<k<l<d, the only partition with equal sums is a+d=k+l. Up to overall sign the endpoints are positive and the interior negative. Set x=k−a=d−l≥1 and y=l−k≥1. Then Σ_Z t²a_t=2x(x+y). The next Taylor coefficient of the quotient requires
```
Σ_O t s_t = 4 Σ_Z t²a_t = 8x(x+y).
```
Reflection of all signs lets us take this required value positive.

Let M be the number of mixed pairs. Their lone positive indices are the partners t XOR 1 of the missing indices in those pairs. Their signs must sum to zero. Every full positive pair contributes at most one to the index sum.

- M=0: only b−2 full positive pairs remain. If b≤8, their maximum is 6, below 16.
- M=2: there are b−3 full positive pairs. The two lone indices differ by at most d−a+2=2x+y+2. At b≤8 the maximum is at most 2x+y+7, strictly less than 8x(x+y) for x,y≥1.
- M=4: there are b−4 full positive pairs. The best two-plus two-minus sum among the four lone indices is at most 2(x+y)+4: moving each index at most one can increase the sorted contrast by at most four. If x≥2, or x=1,y≥2, adding at most four from the full pairs still cannot reach 8x(x+y). If x=y=1 then the four missing indices are consecutive and necessarily contain a full aligned pair, so M=4 is impossible.

For P=128 choose missing indices {1,2,3,4}, sign them plus on {1,4} and minus on {2,3}. Give their lone partners 0 and 5 signs − and + respectively. They contribute 5, and each of the 13 remaining complete positive pairs contributes ±1. Choose twelve to contribute +1 and one to contribute −1, giving total 16 as required. The two wholly missing indices 2,3 form an unrestricted zero pair, so every sign used is legal at the stated minimum price. At larger dyadic widths append complete positive pairs in compensating pairs of index contributions +1 and −1. This leaves all the displayed conditions intact and keeps exactly four missing blocks.

This is a theorem about polynomial probes of the frozen minimum-sign rows, not about prime-gap heights.
