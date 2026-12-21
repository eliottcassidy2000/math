# Signed Collatz common first drops: exponential time mismatch, dense height ratios

[Principia's public Lean reduction](https://www.principia-math.com/api/collatz/file?path=Collatz/Reduction.lean&raw=1) separates cycle exclusion from boundedness of every positive orbit. Its [public notebook](https://www.principia-math.com/watch/collatz) also makes the distinction between exact local evidence and a uniform bias claim useful. Here is an exact local obstruction and construction in our signed-table model, extending [the joint cooling clock](https://github.com/eliottcassidy2000/math/blob/693264db2d2d5459716a05329b468ad740d3a95a/research/collatz-signed-110-spill-synchronization-clock.md), [the ternary common-exit criterion](https://github.com/eliottcassidy2000/math/blob/c84980d27182112ed1f34f89e243e07a498d35a0/research/collatz-signed-cooling-common-exit-ternary-gluing.md), and [the older first-drop/meeting distinction](https://github.com/eliottcassidy2000/math/blob/f62c9092735d6d1943cbe561aba5ff2c501b159b/research/collatz-late-joins-double-exit-and-table-seam.md). It addresses neither open half of the reduction.

Take plus and minus shortcuts T_s, with starts x_s=8^k m−5s in each rail's own k,m. The k copies of 110 climb before the spill y_s=9^k m−5s. Prescribe a common odd z that is the first drop below the corresponding start on each rail, reached at the end of its even cooling. Write (k,a) for the plus ascent and cooling lengths, (l,b) for minus, r=min(k,l), λ=log₂(9/8), P_r=3·9^(r−1).

**Uniform time obstruction.** For all such pairs with r≥2,
```
 |k−l| ≥ (P_r−1−(20/ln 2)8^(−r))/λ.
```
Moreover pairs exist with |k−l|=P_r/λ+O(1) as r→∞. Thus the exponential scale is not a large-seed artifact.

**Height flexibility.** Nonetheless the closure of the first-drop ratio pairs (x_+/z,x_−/z) is the full square [1,2]², even if the shorter ascent length must exceed an arbitrary bound. A shared first-drop *height profile* therefore cannot be used to infer comparable signed ascent lengths.

## Proof

For each rail the earliest cooling step dropping strictly below its own start is
`a=floor(log₂(y_+/x_+))+1` (and the analogous b), whenever it occurs during the even cooling. For s in {±1}, k≥2 and m≥1,
```
log₂(y_s/x_s)=kλ+η_s,
η_s=log₂(1−5s/(9^k m))−log₂(1−5s/(8^k m)).
```
The formula and |log(1+u)|≤2|u| for |u|≤1/2 give |η_s|≤(20/ln 2)8^(−k) separately. For the difference use the sharper bound |η_s|≤(10/ln 2)8^(−k): the logarithms have the same sign, so their difference in magnitude is at most the larger term. Floors therefore give |b−a−(l−k)λ|<1+(20/ln 2)8^(−r). The ternary common-exit condition requires b−a≡P_r mod 2P_r, proving the bound without any seed-size assumption.

For attainment of the exponential scale, fix k=r as the shorter plus ascent. Let H(k)=floor(kλ)+1 and choose b=H(k)+P_k. Because 0<λ<1 there is an integer l solving H(l)=b, and l−k=P_k/λ+O(1). Along the odd progression of common exits choose z arbitrarily large. The integer seeds grow with z, and both strict first-drop conditions then hold: kλ and lλ are not integers, so the finite cooling inequalities are stable once the seed-dependent η terms are small.

For the height statement, each ratio at a common first drop satisfies 1<x_s/z≤2. Along its large-z ray the ratio tends to
`2^(H(k)−kλ)=2^(1−{kλ})` on each rail. The number λ is irrational by unique factorization of powers of 2 and 3. Thus for any open interval of desired fractional parts we can first choose k arbitrarily large with {kλ} therein. With k fixed, the ternary criterion for larger l is exactly
`floor(lλ) ≡ H(k)+P_k−1 (mod 2P_k)`.
The values of lλ modulo 2P_k are dense because λ/(2P_k) is irrational. So l satisfying this congruence can also make its fractional part fall in an arbitrary open interval, with l as large as desired. Now send z to infinity in the compatible residue class. This realizes any open rectangle of the ratio square to arbitrary accuracy. The dense ratios concern two different signed maps; they are not a one-rail collision theorem or a claim of actual divergence.

The proof uses finite residue gluing plus a density statement only for a one-dimensional irrational rotation, not an independence assumption for actual Collatz parity bits. The boundedness and cycle obligations from the public Lean reduction remain separate and open.
