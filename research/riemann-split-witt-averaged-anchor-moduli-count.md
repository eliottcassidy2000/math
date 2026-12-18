# Averaged anchors give a nearly dimension-independent split-Witt count

Let g≥6 be a multiple of three and U the normalized split residual factor of a labelled rational g-node bank, modulo PGL₂(Q). Use the [charged length and sublinear error](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6095a0775759d4496688677dd542447aeefcc28b/sources/frobenius-witt-split-euler-cross-ratio-properness.md), so log U=−D+o_g(D) uniformly as D grows. For 0<u≤1,
```
# {labelled banks modulo PGL₂(Q) with U ≥ u}
  ≪_(g,ε) u^(−c_g−ε),
c_g = 12 X_g/[g(g−2)],
X_g = (g²−1)/4 if g is odd, and g²/4−1 if g is even.
```
For six marks the counting exponent is 4 (with arbitrary ε), rather than the exponent 15 given by a fixed anchor triple and coordinate-height boxing. For large g the new c_g tends to 3; no matching lower exponent is claimed.

## Average over the anchor names before selecting one chart

For an anchor triple T normalize it to 0,1,infinity and write the remaining coordinates as a_i/b_i in lowest terms. Let B_T=∏_i |a_i b_i(a_i−b_i)|. Each quartet contributes to precisely four B_T, so their mean logarithm is 4/binom(g,3) times the log of the complete quartet product. The [exact quartet identity](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b657850e0384e5dce324e43377f07bf145c3e20b/sources/littlewood-witt-euler-quartet-height-law.md) counts an edge of split h|k (h+k=g) with multiplicity binom(h,2)binom(k,2) in that product. Its coefficient in the mean divided by its charge γ(h)=[hk/(g−1)−1_(3 ∤ h)]/3 is
```
18 h(h−1)k(k−1) / [g(g−2)(hk−(g−1)·1_(3 ∤ h))].
```
Since (h−1)(k−1)=hk−g+1, this simplifies to 18hk/[g(g−2)] if 3∤h, and 18(hk−g+1)/[g(g−2)] otherwise. Both are maximized on the allowed splits nearest balanced. For odd g the central sizes are not divisible by three; for even g the exactly central size is divisible by three, and the next size wins after subtracting g−1 on the central split. Thus the maximum is A_g=18X_g/[g(g−2)]. At least one triple has log B_T≤A_g D, and there are only binom(g,3) choices of names for the chart.

## Count by the three-leg product, not by three separate size bounds

For a,b coprime with b>0 and a/b≠0,1, let H=max(|a|,b,|a−b|). In H∈[L,2L), the largest two legs have size at least L/2. If |ab(a−b)|≤Y then the smallest leg is at most 4Y/L². Choosing which leg is smallest, and then its signed value and one of the remaining legs, gives O(L min(L,Y/L²)) possibilities in that box; omit boxes in which no positive leg can be that small. Summing dyadically on either side of L=Y^(1/3) gives **O(Y^(2/3)) rational coordinates**. A dyadic product decomposition for the g−3 remaining slots gives O_g(Y^(2/3)(1+log Y)^(g−4)) tuples with B_T≤Y.

Now U≥u implies D≤(1+η)log(1/u)+O_(g,η)(1), by the sublinear error. Use Y=exp(A_g D), allow the finitely many chart labels, and absorb the logarithm and η into ε. The exponent is (2/3)A_g=c_g.

The average is over the finite set of named anchor triples, not over p-adic places, and a single chosen chart works simultaneously at all primes. The estimate is purely for the split invariant and makes no claim about the nonsplit height axiom.
