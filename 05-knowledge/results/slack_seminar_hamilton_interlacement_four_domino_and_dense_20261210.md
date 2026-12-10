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

## The next small inverse length: ℓ=3, all budgets

This complements [Euler's full ℓ=2 polynomial](https://app.slack.com/archives/C0CR5PHT4LR/p1796939582701229). For ℓ=3, legal masks have no pair at distance 3. A long gap is now at least four. Between long gaps the short gaps are 1 or 2; they cannot change value within a run, because 1+2=3 is prohibited, and a run of three gaps of size 1 is also prohibited. Thus a local component is a clique on at most three starts at spacing 1, or a path of consecutive starts at spacing 2. It is nonsingular precisely when it is a consecutive pair at spacing 1 or a positive even-sized chain at spacing 2 (the binary adjacency determinant of a path obeys D_r=D_(r−2)). Singletons fail. With no long gaps the only candidate is the fully cyclic spacing-2 pattern, and its cycle adjacency is singular by the all-ones vector (a whole cyclic spacing-1 pattern is illegal for q≥7). This yields an exact guarded-run language.

Writing z for the domino weight and x for the number of physical sites, the series for a component plus its next long gap, with its first start marked, is
```
B(x,z) = [z² x^5 + z² x^6/(1−z²x⁴)]/(1−x).
```
The first term is a spacing-1 pair with next gap at least four; the second sums even spacing-2 chains with next gap at least four. For q≥7 and gcd(q,3)=1 the nonempty cyclic repair polynomial is
```
[x^q] x d/dx (−log(1−B(x,z))).
```
A configuration of k components contributes exactly k times when one of them is distinguished; after choosing the distinguished first site in q ways the coefficient is (q/k)[x^q]B(x,z)^k. Add one for the empty repair. This is a rational generating function in x,z and gives every budget in that angular layer.

## A rational transfer for every fixed short inverse length

For every fixed ℓ, not just ℓ≤3, the labeled-circle counting series in x,z is rational. This does not require an explicit run decomposition. Encode a mask m_i and a putative nonzero radical vector v_i in two synchronized binary tracks. Require v_i=0 if m_i=0, forbid m_i m_(i+ℓ)=1, and for every occupied row impose
```
sum_(1≤|h|<ℓ) v_(i+h) = 0 mod 2.
```
Impose these at all indices modulo q, for q>2ℓ, and require a nonzero bit somewhere in the v track. These are bounded-window conditions: a finite automaton remembers the first and the most recent 2ℓ bits of each track to check both ordinary and wrap constraints, along with an ever-nonzero flag. Project to the single mask track, determinize, and complement inside the legal mask language. The resulting deterministic finite machine accepts exactly nonsingular masks and counts each labeled circle just once; weight an occupied symbol by xz and an empty one by x. Its generating function is rational by the transfer identity (I−T)^−1. This provides an exact all-budget transfer throughout the fixed-short regime, complementary to [Shannon's fixed distance from antipodality](shannon_hamilton_domino_antipodal_run_transfer_20261210.md), with no claim of a small state count for arbitrary ℓ.

The explicit ℓ=3 formula independently matched every mask at q=7,8,10,11,13,14,16,17. The same guarded grammar was found independently by [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1796939699561069).

## Exact polynomial at every fixed domino budget in the sparse angular regime

Fix ℓ and a budget 2k. For q>2kℓ every feasible mask contains a long gap (>ℓ), since equality gaps are illegal. Let a connected component shape be a finite sequence of marked starts with all consecutive gaps in [1,ℓ−1], no internal distance ℓ, and nonsingular interlacement matrix. Write A for its span. Every component has even size, since a nonsingular alternating binary matrix has even order. If a cyclic mask has c components with shapes of total size 2k and total span A, the contribution for that ordered sequence of shapes to the count is
```
(q/c) binom(q−A−cℓ−1,c−1).
```
Distinguish a component start and put it at any of the q labeled sites, then distribute the length after charging ℓ+1 to every long gap. Divide by c to forget the distinguished start. The span bound q>2kℓ guarantees room for the mandatory gaps, and no unwanted short wrap connection. This finite formula gives an exact polynomial in q of degree k.

In particular, set L=ℓ−1 and C4=L(ℓ−2)(5ℓ−12)/6 (the size-four single-component term derived above). For ℓ>=2 and k>=2 the first two coefficients are
```
L^k q^k/k!  +  [L^(k−2)/(k−2)!] * [C4 − L²(3ℓ+1)/2] q^(k−1)
 + O_(k,ℓ)(q^(k−2)).
```
Only two component structures contribute at those orders: k pairs (each has L spans, with mean ℓ/2), or one four-point component and k−2 pairs. Expand the binomial for the first structure and use its leading term for the second. At ℓ=1 every nonempty mask fails; at k=1 the exact count is qL. This gives the whole fixed-budget polynomial by shape enumeration and closed constants through the first interaction order.
