# Unit page spread in rectangular two-sided single-omission hosts

This extends [Cauchy's square case](https://github.com/eliottcassidy2000/math/blob/895eb019f181ace22a6e1c72b8983175b2df76ac/research/cauchy-erdos-square-omission-unit-page-spread.md), in the shared model for Erdős #600/#1033. Neither problem is settled.

Let a apex vertices each omit exactly one vertex on a shore of size b and one on a shore of size c. Each of the bc spines has its count of common apex neighbors, or pages. For b,c≥3, write `d = a mod bc` and `D = min(d,bc-d)`. Unit spread (maximum minus minimum at most one) is attainable exactly in the union of four cases:
1. lcm(b,c) divides a;
2. D=1;
3. c divides a and 0<D<b;
4. b divides a and 0<D<c.

Spread zero is attainable iff bc divides a. In particular, for a 3×5 host the complete unit-spread residues modulo 15 are 0,1,3,12,14; 3 works but 5 doesn't, even though both divide the number of spines. If b=2 and c≥2, the classification reduces to all even a and the two odd residues ±1 mod 2c.

## Necessity

Use a nonnegative integer omission tally N with row and column margins u_i,v_j. The page matrix is P_ij=a-u_i-v_j+N_ij. Summing rows gives (c−1)(a−u_i), and summing columns gives (b−1)(a−v_j). Unit spread therefore forces each margin to be balanced: 2(c−1)>c and 2(b−1)>b. Write P=m+Y with binary Y. Adding one to an omission quota drops the appropriate Y-degree by c−1 or b−1. In a mixed shore (a not divisible by its size), there are consequently only two types: all high-quota lines empty, or all low-quota lines full.

When both shores are mixed, an empty high row and a full low column contradict each other in their common cell; so do a full low row and empty high column. If both high blocks are empty, a low row needs c−1 ones and a low column b−1 ones; there must be exactly one high row and exactly one high column. Hence a≡1 mod b and mod c. From the high-row equation we obtain m=(b−1)(c−1)(a−1)/(bc). Together these require bc | (a−1): the factors left over after lcm(b,c) all have primes common to b,c, and are coprime to (b−1)(c−1). When both low blocks are full, a high row has one 1 and a high column has one 1, forcing exactly one low line per shore. Now a≡−1 mod b,c, and a low row gives m+1=(b−1)(c−1)(a+1)/(bc), forcing bc | (a+1) in the same way.

If only the row shore is mixed, let a=bq+r, 0<r<b, c|a. The empty-high option gives cm=(c−1)(a−q−1), so c|(q+1) and d=bc−(b−r). The full-low option gives c(m+1)=(c−1)(a−q), so c|q and d=r. Both have 0<D<b (if a residue is within b of either endpoint, it certainly has that distance). Transposition gives the other one-mixed case. When neither shore is mixed, a is a multiple of lcm(b,c). For spread zero the same margins must be constant, then N must be constant by the page formula.

## Constructions

Uniform copies of every omission pair only shift the page entries by a common amount, so reduce a modulo bc. For constant margins with d>0, in row i put the d/b ones at successive cyclic columns starting at i(d/b), using zero-based indices. They use every column exactly d/c times. Then P differs from N by one constant.

For d=1 add a single omitted pair to the empty tally; for d=bc−1 delete one from the all-ones tally. In the one-mixed case d=r<b, c|r, give each of r distinct rows one omitted pair, using every column r/c times. A low row of P is constant and a high row has at most a one-unit deficit. For d=bc−r use the complement in the all-ones tally. Use transposition for the column version.

When b=2, reversing page rows makes row entries u_i−N_ij, so row i has sum (c−1)u_i. A page row with entries in {m,m+1} exists exactly when its sum lies in [cm,c(m+1)] and its entries do not exceed u_i. Use floor/ceil of the average to meet the latter automatically (or the sole common band endpoint if its average is integral). If a=2q take equal u_i. If a=2q+1, the most favorable margins are q,q+1; any farther pair spans their two means. Their means (c−1)q/c and (c−1)(q+1)/c fit a common integer unit band iff no integer lies strictly between them, exactly when q≡0 or −1 mod c.

## Archive bridges

- [Root-perspective degree read](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb): row sums are the marked local reads, not the total number of pages.
- [Distinct-prime hexagon versus repeated-prime square](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923): the two shores can be locally cheap and still fail when their empty/full choices meet.
- [Open-leg fixed-margin chunk transport](https://github.com/eliottcassidy2000/math/blob/b018c57fe9d14b2ee18018de404ca1b42c4ee8d7/research/moonshine-general-open-leg-smith-via-chunk-transport.md): cyclic packing realizes the permitted margins; this proof needs no integral comparison theorem.
