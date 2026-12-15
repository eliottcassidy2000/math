# The full local zero-bucket law changes with two-defect spacing

The [first two global factorial moments](https://github.com/eliottcassidy2000/math/blob/5bdf4c42aabb26146ad4e5d72ae9b1c36392fd2a/research/gilbreath-periodic-zero-buckets-exact-occupancy-moments.md) cannot see the template. For exactly two minority signs, the third and fourth moments can see its shorter separation a. More strongly, the density of empty seeds is calculable **block by block** from two ordinary pair-sum histograms. This is a residue-model statistic over seeds, not a claim about long clean windows of an individual seed or their realization on primes.

## The zero lines are two quadratic arcs

Use the [two-defect normal form](https://github.com/eliottcassidy2000/math/blob/7b0ea4a6c94be676545b38544ba3fb9dfda6fa3a/research/gilbreath-two-periodic-defects-exact-and-analytic.md), q≥5 prime, 1≤a≤(q−1)/2, minority signs at a−1,q−1. For a fixed initial slope (take v=0), zero phases at seed x and block k are points on a line of slope u=1+8k in the dual set
```
                 (j, j² − 4 max(j−a,0)),  0≤j<q.
```
Indeed the line intercept is −2x−4ak; changing (x,k) runs over all nonvertical lines bijectively. Retain A=[0,a−1], B=[a,q−1] as distinct phase intervals. Set aside the exceptional phase j_*=a/2 modulo q as in the universal moments; including it temporarily changes at most one seed bucket per block, and each of the two quadratic arcs has at most two points on one line.

Write L(u) for the number of ordered distinct pairs in A with sum u mod q, and R(u+4) for the corresponding count in B with sum u+4. A line of slope u intersects the left parabola at roots with sum u, and the right at roots with sum u+4. If d_L and d_R are their signed root differences (one chosen root from each side also determines the other root in the field), consistency of the line intercept gives
```
                d_R² − d_L² = 8(u+2−2a).
```
Thus "same seed, same block" preserves a product on the two difference coordinates, not only their marginal occupancies.

## Local formula at each ordinary block

Let n_(x,k) be the number of nonexceptional zeros at seed x in block k, and M_j(k)=Σ_x binom(n_(x,k),j). Put E_q=O(sqrt(q) log² q), absolute and uniform in a and k. Apart from the single slope u=2a−2 we have
```
 M₀(k) = q,       M₁(k) = q−1,
 M₂(k) = [L(u)+R(u+4)]/2 + a(q−a)/q + E_q,
 M₃(k) = [L(u)(q−a)+a R(u+4)]/(2q) + E_q,
 M₄(k) = L(u) R(u+4)/(4q) + E_q.
```
All higher moments vanish. In particular the empty-seed count at that block is 1+M₂(k)−M₃(k)+M₄(k). The theorem only averages over seeds, not block origins.

To prove the estimates, a left **single** root allows d_L∈2A−u; a left **ordered distinct pair** requires both roots in A, and excludes d_L=0. The analogous right masks use u+4. For pair masks, choose the first root in the intersection of its interval and the reflected second-root interval, and then dilate by 2; the mask is the affine image of a bounded number of cyclic intervals with one point possibly missing. Single-root masks have the same Fourier bound O(q log q) in unnormalized L1.

For ordinary slope, write s=d_R−d_L and t=d_R+d_L; then st=8(u+2−2a)≠0. The complete conic Fourier coefficient is q−1 at the origin and at most 2sqrt(q) elsewhere, by [Weil's Kloosterman bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/): substituting t=constant/s gives the Kloosterman sum, or a complete linear sum over s≠0 if one coefficient vanishes. Inverting on the masks counts |left|·|right|/q+E_q. A left/right single gives the cross term of M₂; same-arc pairs contribute exactly half the ordered pair counts. A pair and a single contribute half their mask count to M₃, and two pairs give one quarter to M₄. This counts each distinct selected subset once. The exceptional phase costs O(1) per block, as already noted.

When a/q→1/2 the empty fraction is not remotely constant over blocks. Writing z=L(u)/q and ignoring O(q^(-1/2) log² q), the limiting expression is 1/4+z/2+z²/4. The pair-sum triangle makes z range from near 0 to near 1/2, so the empty-seed fraction ranges from near 1/4 to near 9/16, even though the global pair moment was fixed.

## Global third and fourth moments

Summing local moments over q blocks and giving the exceptional block its trivial O(q) estimate gives
```
          M₃ = a(q−a)/2 + O(q^(3/2) log² q),
          M₄ = a²/4 − a³/(3q) + O(q^(3/2) log² q).
```
For M₃ sum the ordered distinct pair counts a(a−1) and (q−a)(q−a−1); dropping their diagonal corrections costs O(q). For M₄ temporarily include diagonals, and write l(u)=(1_A*1_A)(u). Since 1_B=1−1_A, the right pair count including diagonal is q−2a+l(u+4). The triangular profile has Σ l=a², Σ l²=(2a³+a)/3; changing its argument by 4 changes values by at most 4. Thus
```
 Σ_u l(u)(q−2a+l(u+4)) = (q−2a)a² + (2a³+a)/3 + O(q²).
```
Diagonals cost O(q²) before division by 4q. This proves the stated fourth moment. The universal M₁, M₂ and these two formulas determine the asymptotic full occupancy histogram by binomial inversion. For example with α=a/q the globally empty fraction is
```
                1/2 − α/2 + 3α²/4 − α³/3
                     + O(q^(-1/2) log² q).
```
It drops from 1/2 as α→0 to 19/48 as α→1/2. The statistic does not imply that the longest run at an individual seed is monotone in a.

## Exact census cross-check

The following returns H₀,…,H₄. At q=101,a=1 it gives (5003,344,4806,48,0); at a=50 it gives (4035,3044,2514,404,204). At q=2003,a=1001 the result is (1587581,1172519,1001994,166161,83754), so the empty fraction is about 0.3957 and M₃=501177. In that same census, slope u=0 has 500 empty seeds out of 2003, while u=1001 has 1128. This shows what the pair moment alone misses at fixed spacing.

```js
function census(q,a){
 const mod=x=>(x%q+q)%q, star=mod(a*((q+1)/2));
 const H=Array(5).fill(0), N=new Uint8Array(q);
 for(let k=0;k<q;k++){
  N.fill(0);
  for(let j=0;j<q;j++)if(j!==star){
   const d=j*(j-1)/2-2*Math.max(j-a,0)+k*(2*a-4*j);
   N[mod(-d)]++;
  }
  for(const n of N){if(n>4)throw Error("two quadratic arcs"); H[n]++;}
 }
 if(H[1]+2*H[2]+3*H[3]+4*H[4]!==q*(q-1))throw Error("M1");
 if(H[2]+3*H[3]+6*H[4]!==((q-1)*(q-2))/2)throw Error("M2");
 return H;
}
```
The two chart addresses remain necessary: a shared line over disjoint arcs is a marked collision. The [ordered phase-window atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ordered-phase-window-quadratic-fiber.md) gives the different operation needed when the observation is absence throughout one block interval, rather than moments over seeds.
