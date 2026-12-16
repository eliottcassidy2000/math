# Classifying all optimal wide Pascal packets at binary precision

**Independent overlap registers, with the seed term supplied.** For apex modulus 2^(m+1), m≥3, and width at least the depth, the optimal read count is already known from the [two independent all-precision derivations](https://github.com/eliottcassidy2000/math/blob/f1462b1d845ac5f17ea478485a091cc4997a4b48/research/gilbreath-joint-apex-all-binary-precisions-exact-wide-count.md), [second proof](https://github.com/eliottcassidy2000/math/blob/51eb262e133915921490a2f04a63510accb98171/research/gilbreath-full-width-all-binary-precision-pooling.md). Here we classify **all** optimal component partitions and count the minimum fixed interval menus. The output is still a residue measurement result, not a bound on the actual prime wall.

Let G_n=(1−X)(1+X)^(n−1) and P be the least power of two at least the row exponent n. Let q be the largest active dyadic period, that is, G_n vanishes modulo 2^m on period q. For n≥3, q≥2 and 2q≤P. Let
```
δ = (m+1)q − n > 0,
R = min(q, the least power of two at least δ).
```
Then **every** optimal partition is the periodic lift of a perfect matching in the disjoint union of R complete graphs on residue classes modulo R in Z/(2q). Two different residues can be paired precisely when their difference is divisible by R. Thus there are ((2q/R−1)!!)^R optimal partitions, prior to choosing the actual tree of reads in each part. At rows 1 and 2 the canonical classes are the singletons modulo their active period.

## Why only these pairs can occur

First recall the cyclic threshold with a short proof. On period s≥4 dyadic, put u=s/2. For a primitive s-th root ζ the 2-adic valuation normalized at 1−ζ gives v(2)=u and v(G_n(ζ))=n: −ζ is also primitive. Thus the image at X^u+1 is divisible by 2^j iff n≥ju. The image at X^u−1 is the previous cyclic period. Writing the cyclic representative A+X^u B gives the two images A+B and A−B with degrees below u. At n=(m+1)u the second image vanishes mod 2^(m+1), as does the first by induction on periods (for period two, G_2 already vanishes exactly). At n=(m+1)u−1 the first image still vanishes mod 2^(m+1), while the second does not, so the two cannot come from A and B divisible by 2^m. This gives the sharp threshold (m+1)s/2 by monotonicity on multiplying by 1+X. The base period 1 threshold is 1; period 2 threshold is 2. The cyclotomic valuation assertion follows also by the Eisenstein polynomial (1+T)^u+1 for the translate of ζ; divisibility in its integral basis is coefficientwise.

A Boolean balanced group is periodic modulo P, hence literally so, since the mod-two polynomial is (1+X)^n. If its current period s≥4q, then n<(m+1)q≤(m−1)s/2. Divisibility at ζ forces the indicator itself to be divisible by 2 in the cyclotomic integral basis, whose coefficients are the differences of two Boolean halves. Therefore the halves agree. Repeat until its period divides 2q. No singleton in that period balances, so to attain q groups every group has exactly two residues there.

An antipodal pair balances because it is the lift of one residue modulo q. For a nonantipodal pair with spacing d, the cyclotomic valuation of its sum is exactly t=2^v₂(d)≤q/2 at a primitive (2q)-th root. Its product with G_n has valuation n+t. If n<(m+2)q/2 and q≥4, then n+t<mq (using m≥3), so the pair already fails modulo 2^m. Otherwise the lower-period image of the product vanishes mod 2^(m+1), because even G_n does. The two-image test now says the pair balances iff n+t≥(m+1)q, i.e. t≥δ. When q=2 the lower-period image vanishes identically at these rows, so the same criterion works directly. Also, if t≥δ, then n≥(m+1)q−q/2≥(m+2)q/2, so necessity and sufficiency agree. This proves the clique description.

## Counting the actual interval menus

Fix one row. Prefix sites are 0,…,n+k−1. Put c=floor((n+k)/(2q)); residues have either c or c+1 representatives. In an allowable clique let h count the heavier residues and l count the lighter ones. If x matching edges are mixed, the count of matchings there is
```
binom(h,x) binom(l,x) x! (h−x−1)!! (l−x−1)!!
```
with x allowed only when h−x and l−x are nonnegative even, and with (−1)!!=1. A paired packet has 2c, 2c+1 or 2c+2 sites. Since an optimal menu is a tree on each packet, weight each mixed pairing by (2c+1)^(2c−1), each light-light pairing by (2c)^(2c−2), and each heavy-heavy pairing by (2c+2)^(2c). Sum over x and multiply across the R cliques. This is a direct count of fixed interval sets, not oriented lists of reports. It distinguishes uniqueness of the packet partition from uniqueness of the interval menu. The first two rows use Cayley's count on each of their singleton residue classes instead.

For example at overlap modulus 8, n=13,14,15 have q=4 and respectively R=4,2,1. The optimal packet partitions increase from 1 to 9 to 105 without changing the row's report count. At n=15 all matchings on the eight doubled-period addresses are legal. At overlap modulus 16, n=15 still has the unique coset partition.

## Shortest total span at the minimum report count

The same classification prices locality without increasing the number of reads. Let L=n+k be the number of prefix sites, s=2q, and let H=L mod s be the number of heavier residue classes. Let U be the number of cliques with an odd number of heavier residues. Then the minimum sum of interval lengths, among menus with the minimum report count, is
```
q(L−2q) + qR + U(q−R).
```
In fact a tree joining an ordered set of sites has total length at least its span, achieved by joining consecutive sites. For a residue r let ℓ_r be its length from first to last occurrence. Two residues of the same weight, at distance d within the period, span (ℓ_r+ℓ_j)/2+d. One heavy and one light residue span (ℓ_r+ℓ_j)/2+q, since all heavy residues precede all light residues in the period. So each same-type pair costs at least R above the half-span baseline and each mixed pair costs q≥R. In a clique, both weight classes occupy contiguous runs in the sorted residue list. Pair adjacent equal-weight residues, leaving one mixed pair exactly if the heavy count is odd; that simultaneously attains every lower bound. Sum the half-spans to get s(L−s)/2. More explicitly, if H=aR+b with 0≤b<R, then U=b for even a and U=R−b for odd a.

At row 15, overlap modulus 8 and width 64, L=79, q=4 and R=1. All 105 packet partitions use 75 intervals, but the minimum total span is 291. The canonical antipodal packets cost total span 300. This is a difference in locality, not report count or numerical precision.

## Totals at dyadic depth

For a dyadic depth N≥2 set L to the largest power of two at most N/(m+1), floored at 1. Summing row components gives
```
sum q_n = 2L(N+1) − 3 − 4(m+1)(L²−1)/3.
```
Indeed start from 2N−1 and add a jump of size j at row (m+1)j for each power j=2,4,…,L. Subtract from Nk+N(N+1)/2. For fixed precision and full width the leading coefficient is 3/2−2/B+4(m+1)/(3B²), with B the least power of two at least m+1. In particular modulo 32 costs 5,559 reads at depth and width 64, also checked in the [elementary low-precision proof](https://github.com/eliottcassidy2000/math/blob/0c85648a2020379a81c678a6617f9aea9e624293/research/gilbreath-full-width-pascal-pools-mod32-exact.md).

## Pair classification replay

```js
for(let m=3;m<=8;m++)for(let n=3;n<=64;n++){
 let q=2;while((m+1)*q<=n)q*=2;
 const s=2*q,M=2**m;
 let z=Array(s).fill(0);z[0]=1;
 for(let j=1;j<n;j++)z=z.map((v,i)=>(v+z[(i+s-1)%s])%M);
 const g=z.map((v,i)=>(v-z[(i+s-1)%s]+M)%M);
 const R=Math.min(q,2**Math.ceil(Math.log2((m+1)*q-n)));
 for(let j=1;j<s;j++){
  const balances=g.every((v,i)=>(v+g[(i+s-j)%s])%M===0);
  if(balances!==(j%R===0))throw Error([m,n,q,j,R]);
 }
}
```
