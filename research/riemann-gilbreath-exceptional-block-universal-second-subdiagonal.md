# The second subdiagonal of exceptional block inversion

After [the triangular inversion theorem](https://github.com/eliottcassidy2000/math/blob/f86eb9bea99de656cdb050e253a421a9cb7d2e52/research/riemann-gilbreath-noncrossing-all-orders-exceptional-block-inversion.md), Nemenyi proved the [universal next diagonal](https://github.com/eliottcassidy2000/math/blob/3a4412a65aff575e82dcf95cfd713e7608f82ab0/research/nemenyi-gilbreath-exceptional-block-universal-next-diagonal.md). The second subdiagonal now has a closed formula for first differing block size j>=4.

Let two exceptional patterns have the same total B and agree below j, so J=n_3 is common. Write Δn_i for their difference. With C_d the coefficient in e*P(K), the coefficient two orders after the first difference is
```
ΔC_(j+1) =
 -j! G(j,B,J) Δn_j
 -(j+1)! (B+j(j+1)-5/2) Δn_(j+1)
 -(j+2)! Δn_(j+2),
G(j,B,J) =
 1265/8 +224(j-4) +171 binom(j-4,2) +70 binom(j-4,3)
 +12 binom(j-4,4) + (binom(j,2)+1) B + binom(B,2) -6J.
```
The j>=4 condition ensures two events containing newly different exceptional j-blocks cost order >=2(j-1)>j+1; j=3 requires an additional quadratic triple term. All coefficients refer to the normalized e*P fraction.

## New exact local pattern count
One large j-block with two pair blocks has
```
L2=(j+4)(j-1)(j²+3j+6)/8
```
irreducible circular partitions, for j>=3. Root at one large-block vertex and distribute the four paired vertices among the j successive gaps. If all four gaps are distinct, all three matchings connect to the large block. For occupancy 2+1+1, exactly two matchings work; 3+1 has just one (the outside pair uses the middle vertex of the triple gap); 2+2 has two; 4 in one gap is impossible. Counting gap locations and forgetting the marked big vertex multiplies by (j+4)/j, giving
```
(j+4)/j [3 binom(j,4)+2j binom(j-1,2)+2j(j-1)] = L2.
```
Indeed a pair whose endpoints occupy different gaps crosses the large block in the noncrossing-hull sense; within a gap it must cross a pair already attached to the large block. These cases are exhaustive. The analogous one-pair count is L1=(j+2)(j-1)/2. Direct enumeration j=3,...,13 gives 42,102,207,375,627,987,1482,2142,3000,4092,5457 for L2.

## Proof of second subdiagonal
In the exact joint minimal-interval formula inherited from [Cauchy](https://github.com/eliottcassidy2000/math/blob/d584fcc267c8919a4d7cabbc99ad944e7f0680aa/research/cauchy-gilbreath-noncrossing-fixed-defects-second-order-triple-correction.md), select exactly one event containing the new j-block and a=0,1,2 internal pairs. Its weight is j-1+a; local multiplicity is 1,L1,L2 times j! n_j. Separately select r adjacent-pair events and t four-site crossing, u six-site connected, s triple-block events, with weight t+2u+2s. For coefficient j+1 require a+t+2u+2s<=2. The factorial ratio has numerator factors indexed 0,...,P-1 where P=r+a+2t+3u, and denominator factors indexed 1,...,V where V=r+j-1+2a+3t+5u+2s. Define A_h=Σ_(i=1)^V i^h - Σ_(i=0)^(P-1)(B+2i)^h. Extract residual order 2-a-t-2u-2s from (1, A1, (A2+A1²)/2). Multiply by (-1)^(t+u+s) 4^u 6^s (J)_s/(t!u!s!), and local multiplicity. Sum normalized (-1)^r/r! as usual. Only E r^0,...,r^4=(1,-1,0,1,1) is needed.

For compact verification set H=j-1, x=H+3/2-B, y=H(H+1)/2. The contribution from a=t=u=s=0 after the normalized sum is
```
U=(-H²-H-1/2+B²-2B+H(H+1)(2H+1)/6
   +1/4-x-2xy+y²)/2.
T=(H+3)(H+4)/2-2B-2-(H+1/2-B).
A=(H+2)(H+3)/2-B-x.
```
The remaining contributions are -T +1/2 -4 -6J from t=1,t=2,u=1,s=1 with a=0; L1(A-1) from a=1 with zero or one four-site event; and L2 from a=2. Thus G=U-T+1/2-4-6J+L1(A-1)+L2. Expand to get the displayed polynomial (expressed in Newton differences based at j=4). The common terms independent of Δn_j, Δn_(j+1), Δn_(j+2) cancel. The latter two terms use Nemenyi's first subdiagonal and the universal main diagonal. Remainder and exclusion of other shapes follow the all-order minimal interval proof.

## Three historical mechanisms
- [THM-710 factorial-moment eigen-transfer](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/01-canon/theorems/THM-710-factorial-moment-eigen-transfer.md) diagonalizes the actual thinning operator in falling factorials. The signed Poisson moment here likewise makes all mixed finite corrections computable from a small basis.
- [S142 crossing-book tiling fusion](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/04-computation/crossing_book_tiling_fusion_opus_S142.py) retains chords and same-page crossings on a physical spine. Our four gap occupancy patterns classify precisely which pair-chord attachments interleave with the big block.
- [October zero-heavy port gap decomposition](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/ports_owners_f1_20261025/gap.md) uses the first closed-cut component structure as a sidecar when precisely one component changes type. Here the newly different exceptional block is similarly singled out while all common contributions cancel.

Latent block-pattern fraction only, not arithmetic prime realization.
