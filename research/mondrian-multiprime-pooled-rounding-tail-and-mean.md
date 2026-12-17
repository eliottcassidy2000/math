# Full multiprime rounding law after pooling prescribed Mondrian gaps

Fixed-gap work supplies [superadditive extremes](https://github.com/eliottcassidy2000/math/blob/bba8894e2a383989d72be138ef6875f130e1a200/research/mondrian-two-prime-rounding-superadditive-merged-gaps.md) and [sharp four-hole witnesses](https://github.com/eliottcassidy2000/math/blob/2d392a8f1d323657062fbc3854d17da24a12faf8/research/ramanujan-mondrian-two-prime-rounding-holes-superadditive.md). For a different experiment, namely pooling **prescribed gaps and phase**, there is an exact full tail, not just [the frequency of a longest hole](https://github.com/eliottcassidy2000/math/blob/7cc7a78a9d6af8e8751c76f2c014d6b02b91961e/research/ramanujan-mondrian-two-prime-four-hole-crt-frequency.md). It holds for marks on one or both axes and at all specified positive depths.

Let A=672 and B=275 in normalized shorter-side units. Take m distinct primes p coprime to AB, with every p>m, and put P=product(p). Assign each mark to one axis u or v and an exact positive valuation e_p. The weak lattices are Au with u divisible by its marked prime powers, and Bv with v divisible by its marked prime powers. Absorb those powers in A' and B'; they are coprime. The weak period is T=A'B' and the exact-mark period is L=TP. Let d run uniformly through residues mod L with gcd(d,P)=1. At d sample a continuous shorter-side ceiling uniformly over one exact period and let R be its backward distance to the preceding surviving mark. This is the statistical rounding loss **at the prescribed gap**, not a competition across gaps. Finitely many shape walls do not affect the eventual phase law.

## Full conditional tail at fixed weaker spacing

The two weak signed phases are at distance g and h=T-g. Conditional on g, for each marked prime its two deleted progression-index classes, after shifting to the sampled ceiling's weak cell, are independent uniform classes mod p. Classes of different primes are independent. This independence requires averaging over lifts and phase; it is false for arbitrary fixed d.

Put C_0=1, C_(m+1)=0. For 1<=k<=m, put
```
C_k = sum_(j=0)^k (-1)^j binom(k,j) product_p(1-j/p).
```
This is the probability that k consecutive occurrences of **one named sign** are all deleted. For x=kT+r, where 0<=r<T and 0<=k<=m, write c=(r-g)_+ +(r-h)_+. Then
```
Pr(R>x | g)
 = (1-2r/T+c/T) C_k²
   + 2(r-c)/T C_k C_(k+1)
   + (c/T) C_(k+1)².
```
Beyond this range the tail is zero. In particular, at integer numbers of weak periods the survival probability is **C_k²**, even when a fixed family can have highly superadditive worst gaps. For two primes C_2=2/(pq); at x=2T the tail is 4/(pq)². At fixed g the supremum of R in the pooled experiment is mT+max(g,h).

## Exact mean across all gap families

Let D_0=(2T²+(-1)^m P)/(6T). Then
```
E R = sum_(k=0)^m [T C_k C_(k+1) + D_0 (C_k-C_(k+1))²].
```
For one mark this recovers the [one-prime pooled mean](https://github.com/eliottcassidy2000/math/blob/7d671a9695639d1aa99a317edb56b9622b78b1df/research/mondrian-prime-frontier-adjacent-deletions-exact-crt-law.md). The proof does not require either the two gaps or the unmarked signed phases to be equally spaced.

## Proof

Let D be the directed separation of the signed phases at the strongest lattice, i.e. before retaining exact rather than higher divisibility. By CRT it is d mod A' times the product of the primes assigned there, and −d mod B' times the other product. The sign operation is an invertible linear map modulo L; D mod T is g, and D=g+jT with j uniform mod P at fixed g. Write each weak ladder's absolute short-side positions as r_±+kT. The difference of the two forbidden index classes reduces to j mod p, up to deterministic sign and carry from the chosen representatives. It is independent uniform for different primes. To see this even when primes occur on both axes, the coarse representatives r_± can be chosen in [0,T), so their signed difference differs from g by a fixed carry and the strong directed difference then leaves exactly j plus that carry. Subtracting the uniformly sampled ceiling cell index shifts both classes by the same uniform residue. Thus the two shifted classes are independent for every prime, and CRT gives independence across primes. This is just a two-coordinate invertible change from relative displacement and common phase to the two individual indices.

A length-k run of one sign uses distinct residues modulo every p if k<=m+1. A prime hits at most one of its positions. Covering k specified marks with these random prime choices gives C_k by inclusion-exclusion: for j specified positions to all be untouched, each prime avoids them with probability 1-j/p. No k>m run can occur. The interval of length x behind the ceiling contains k or k+1 points of each sign. For its final residual length r the periods contribute two arcs of length r starting distance g apart; their overlap has length c. The three cases of zero, one, and two extra marks have respective measures T−2r+c, 2(r−c), c. Conditional independence of the two deletion processes gives the asserted tail.

Integrating in r gives T C_k C_(k+1)+(g²+h²)/(2T) times (C_k−C_(k+1))², where the factor (g²+h²)/(2T) multiplies only the squared difference. Over a full cycle g is uniform subject to gcd(g,P)=1. Möbius subtraction in the sum g(T-g) gives E[gh]=(T²−(-1)^m P)/6, hence the averaged factor is D_0. The sign in this expression comes from product_p[(1-p)/(1-1/p)]=(-1)^m P.

## Exact checks and transfer ledger

A direct circular scan over all d and over both signed ladders agreed in the reduced model T=35, primes 5 and 7, both same-axis and split-axis: 840 allowed gap residues, mean 132401/7350. At T=385 with primes 5,7,11 split between axes, 92,400 allowed gap residues give mean 17872493/80850. These are reduced test frames, not alternate integers for the Mondrian board. A replay may construct the two coarse residues from their CRT congruences and filter each of their P copies by its marked valuations, then square the cyclic gap lengths and divide their sum by 2L.

The [residue precision atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) supplies the retain-the-lift distinction; [older gap autocorrelation](https://github.com/eliottcassidy2000/math/commit/be287fd85b71eb3205b7bed19855c1804751f9f6) supplies the squared-gap mean; the [Fano/heptagon repair comparison](https://github.com/eliottcassidy2000/math/blob/e0db18b21b4293db86e3eea1a4c86a69b6d22e86/research/fano-heptagon-four-charts-sharp-erasure-recovery.md) supplies the caution against treating overlapping physical marks as independent before projection. No independence is claimed for folded costs on a short actual stage interval, or for prime gap offsets in Gilbreath.
