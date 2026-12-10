# Four-domino and full dense-edge enumerations from the inverse-winding board

December 10, 2026. Extends [Euler's inverse-winding interlacement criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796939571420399) for one flexible balanced layer and an already Hamiltonian rotation. Write q for the number of sites, ℓ=min(u^−1 mod q,q−(u^−1 mod q)). In rotation order each chord has length ℓ. Distinct starts with circular distance ℓ are incompatible; for legal starts the interlacement matrix has an edge at circular distance <ℓ. The [Cohn–Lempel equality](https://doi.org/10.1016/0097-3165(72)90010-6) says it yields one cycle exactly when that matrix is nonsingular over F₂.

## Sparse angular regime: exact four-domino coefficient

For q>=4ℓ, ℓ>=2, the number of four-domino Hamilton repairs is
```
(q/2)(ℓ−1)^2(q−3ℓ−1)
  + (q/6)(ℓ−1)(ℓ−2)(5ℓ−12).
```
At ℓ=1 it is zero. In a legal four-start mask at least one circular gap is strictly greater than ℓ (a gap equal to ℓ is illegal). Call such gaps long. No interlacement crosses a long gap. With two or more long gaps, nonsingularity therefore requires exactly two separated two-start components. Put their two internal gaps in [1,ℓ−1]; for internal gaps a,c the two long gaps have q−a−c−2ℓ−1 choices. Distinguish one pair, placing its first point in q ways, then divide by two. This gives the first term.

With one long gap cut there. The three short gaps a,b,c lie in [1,ℓ−1]; q>=4ℓ automatically makes the fourth gap long. Pfaffian parity is
```
1 + 1_(a+b<ℓ and b+c<ℓ) + 1_(a+b+c<ℓ).
```
Exclude a+b=ℓ, b+c=ℓ, a+b+c=ℓ for legality. There are (ℓ−1)(ℓ−2)^2−(ℓ−1)(ℓ−2)/2 triples left: at fixed b delete one value each from a and c, then remove the exact span cases. The singular cases among these are precisely both short pair sums <ℓ with span >ℓ. At fixed b their count is t(t−1)/2 with t=ℓ−b−1, yielding binom(ℓ−1,3) in total. There are q choices for the first start after the unique long gap. This produces the second term.

## Dense angular extremes: the entire repair polynomial

If q is odd and ℓ=(q−1)/2, any two compatible starts interlace, so every even-sized legal start set works. The forbidden distance ℓ makes one cyclic adjacency graph (ℓ is a unit). Thus the repair coefficient at j is zero for j odd, and for even 0<=j<=floor(q/2) is
```
q/(q−j) * binom(q−j,j).
```
This is the cycle independence count, obtained by placing at least one zero between successive ones and dividing by the number of ways to mark a one.

If q=2m and ℓ=m−1 is a unit, m is even. Among legal starts the only noninterlacing distance left is m. A pair of antipodal starts gives two equal rows in the interlacement matrix, and in its absence the matrix is complete and nonsingular exactly for even size. Relabel by the unit ℓ: the two prohibited distances become 1 and m. This is the Möbius ladder, whose rung columns have states empty/top/bottom. Adjacent columns cannot select the same occupied side, and the wrap exchanges sides. Put λ± for the two roots of
```
λ²−(1+z)λ−z=0.
```
The all-size independence polynomial of the twisted ladder is λ_+^m+λ_-^m−(−z)^m. Indeed the 3×3 transfer with weight z on arrivals at an occupied side commutes with swapping those sides; on the symmetric component it is the matrix [[1,2z],[1,z]] and on the antisymmetric component it is −z. The twisted trace acts as +1 and −1 respectively. Keep only even degrees for Hamilton repairs. These formulas handle the two maximally dense inverse-winding boards for every budget; they do not assume that all circulant interlacement boards are complete.

Independent subset replay checked every sparse four-domino case through q=24, and compared the full dense polynomials with direct masks at odd q=5,7,...,17 and even q=4,8,12,16.
