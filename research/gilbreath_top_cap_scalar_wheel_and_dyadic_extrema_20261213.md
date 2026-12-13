# A scalar wheel replaces the top-height single-mark rectangle

Let M≥2 be the cap on the normalized prime half-gaps (raw gap divided by two, minus one). Assume M≡2 mod 3. In [Shannon’s top-height reduction](https://github.com/eliottcassidy2000/math/commit/08272366d130c055eab1612eca80fbf4521bbf2e) a positive-depth apex attaining M has precisely one zero leaf, with k and l high leaves on its two sides. Lucas says k & l=0 and the depth is d=k+l. Put N=M+1, and let p be the first odd prime not dividing N. Define H to be the largest power of two at most p−2.

**Exact all-congruence deadline.** For each odd prime q≤2H+1 not dividing N, let r_q=N⁻¹ mod q in [1,q−1]. Set
```
B(q,r) = q−3       if r=1
         2q−2−r    otherwise.
```
The largest depth whose maximal-height pattern passes every prime wheel is exactly
```
min( 2H−1,  min_q B(q,r_q) ).
```
More strongly, at any depth no larger than this, *every* carry-free split with k,l≤p−2 passes, and above it none do. Some depth-zero statements are vacuous with respect to low vs high marking; the formula here is for the single-low family, which suffices at positive depths. For actual consecutive primes beyond the tested primes this is an unconditional upper bound, not an existence claim. It excludes only the original top height, not every orange cell.

## Why the two coordinates collapse for yes/no

Dividing by the high step and translating as in the marked rectangle, the visits at q not dividing N are [-k,0] and [r,r+l] modulo q. The first can have a vacancy only when k≤q−2, and the second only when l≤q−2. The smallest such q, p, forces both bounds for every relevant q. The complement of the first interval is [1,u], u=q−1−k. If r=1, the second covers it iff r+l≥u, i.e. d≥q−2. If r≥2, covering 1 requires wrapping. If r≤u, the gap just before r remains uncovered (l≤q−2 forbids wrapping all the way there). If r>u, coverage occurs precisely when r+l−q≥u. Both cases amount to r+l≥q+u, or d≥2q−1−r: when r≤u this inequality cannot hold. Negating gives the displayed scalar thresholds.

Carry-free pairs k,l≤p−2 have sum at most 2H−1, and every d from zero to that maximum has such a pair: put its highest single bit on one side, all lower bits on the other. Primes dividing N see at most two visited residues (mod 2 is automatic); primes larger than 2H+1 have more residue classes than the at most d+2 positions. This proves the exact minimum and the all-splits assertion. The *number* of vacancies still depends on the position of the mark. At q=5,r=3,d=3, the splits (0,3) and (1,2) pass with one and two vacancies respectively. In general the count is
```
V(q,r,k,l) = max(0,min(u,r−1)−max(1,r+l−q+1)+1) + max(0,u−r−l).
```
Thus the scalar compression does not preserve the number of possible starts or the local sieve weight.

## Exact largest deadline at each first excluded prime

For every odd prime p≥5, the upper bound 2H−1 is attained by infinitely many normalized caps with first excluded prime p, in the all-congruence model. Require N divisible by the odd primes below p. At every odd prime q from p through 2H+1 prescribe N≡(−H)⁻¹ mod q. These requirements are compatible by CRT and keep p excluded. Choose (k,l)=(H,H−1). At every tested q≥p its two intervals are [-H,0] and [-H,−1], hence their union cannot cover q classes. At the smaller primes the two-residue condition applies. This saturates the scalar bound. No theorem here asserts that a prescribed maximal word occurs as actual consecutive prime gaps.

For example p=11 gives universal wheel maximum 15. An explicit positive N is obtained by requiring divisibility by 3·5·7 and choosing the inverse of −8 at 11, 13 and 17; then use (k,l)=(8,7). The construction keeps the support ceiling (dyadic arithmetic) separate from the vacancy mass (sieve arithmetic).

## Replay

The checks use direct cyclic occupancy, independent of the scalar test. They include composite moduli as an additional check of the geometry (the arithmetic application uses primes).
```javascript
let count=0;
for(let q=3;q<=44;q++)for(let r=1;r<q;r++)
for(let k=0;k<=q-2;k++)for(let l=0;l<=q-2;l++){
  const s=new Set;
  for(let j=-k;j<=0;j++)s.add((j+q)%q);
  for(let j=0;j<=l;j++)s.add((r+j)%q);
  const B=r===1 ? q-3 : 2*q-2-r, u=q-1-k;
  const V=Math.max(0,Math.min(u,r-1)-Math.max(1,r+l-q+1)+1)+Math.max(0,u-r-l);
  if((s.size<q)!==(k+l<=B) || V!==q-s.size)throw Error([q,r,k,l]);
  count++;
}
if(count!==894915)throw Error(count);
```
