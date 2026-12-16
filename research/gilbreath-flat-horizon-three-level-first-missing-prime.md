# The cap-18 flat horizon has exactly three levels past prime 107

Keep only the six marked head positions before the flat run, and then L consecutive *marked* flat positions in the cap-18 prefix. The marks have full offsets 2(ja+b_j), with b=(0,0,2,9,17,17) for j=0,…,5 and b_j=35 for j=6,…,L+5. Here a is a positive integer. A prime-wheel pass means the resulting list of translates is admissible, not that they actually occur consecutively. The moving right correction strip is not included.

The [first-missing-prime horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/cebaa439a75831718ba8feb13332231ba7772cb0/abstract-concepts/gilbreath-first-missing-prime-and-exact-tail-horizon.md) has a short exact classification. Let p be the least odd prime not dividing a. If p>107, put
```
D = {−7, −35/4, −11, −13, −18} modulo p.
```
The largest admissible L is exactly p−1 when a is not in D, p−2 for a in D other than −35/4, and p−3 for a=−35/4 mod p. These are respectively p+4, p+3 and p+2 consecutive-gap **targets** before applying any primality test.

**Inverse law.** For L≥109, put B=∏_(3≤l≤L, l prime) l. The smallest locally admissible a is either B or 2B. More precisely, take 2B exactly if one of these holds:
- L+1 is prime and B mod (L+1) belongs to D;
- L+2 is prime and 4B+35≡0 mod (L+2).

Otherwise take B. The doubling case already occurs at L=136: B≡124≡−13 mod 137, and 2B escapes. Another occurs at L=316 in the −35/4 residue. These are statements about the six-head-plus-flat prefix, not the completed packet.

## Why only the last two missing residues matter

At an odd prime q dividing a, the offsets collapse to {0,2,9,17,35} up to a factor two. That set does not cover the residues at 3 or 5, and has cardinality below every q≥7. If q does not divide a, q flat marks would cover all residues, so L<q is necessary. If q−L≥7, even six additional head marks cannot cover the residues left by the flat run.

In the remaining cases, scale the half-offsets by a⁻¹ and subtract 35a⁻¹. The flat run now reads 6,7,…,L+5 modulo q. If d=q−L, the missing residues are the d consecutive integers 6−d,…,5 modulo q. A head mark j can fill a missing slot t only if
```
a ≡ (35−b_j)/(j−t) mod q.
```
For q>107, the case j=t cannot help and all displayed nonzero denominators are invertible. For d=1 the t=5 list gives D. For d=2, intersect the t=4 and t=5 lists: just −35/4. For d≥3, the additional t=3 list already leaves an empty intersection. Distinct rational numbers among these lists do not collide modulo any prime above 107, by the integer cross-product check below.

Thus the least missing prime p determines the exact cutoff: every smaller prime divides a, and for L≤p−1, every larger odd prime q has q−L≥3 and cannot obstruct. This addresses all primes, not just a wheel truncation.

For the inverse law every q≤L must divide a, so B is a mandatory factor of the shift. At any prime above L, only q=L+1 and q=L+2 can obstruct by the catalogue, and at most one of them is prime. By the same determinant test, D and 2D are disjoint modulo every prime above 109. If B fails the only possible local test, 2B therefore passes it. This proves the sharp two-choice formula.

## Small exact catalogue replay

```js
const b=[0,0,2,9,17,17];
const F=t=>b.flatMap((v,j)=>j===t?[]:[[35-v,j-t]]);
const same=([n,d],[m,e])=>n*e===m*d;
const D=F(5), H=F(4), J=F(3);
const I=D.filter(a=>H.some(b=>same(a,b)));
if(I.length!==1||!same(I[0],[-35,4])||I.some(a=>J.some(b=>same(a,b))))throw Error('catalogue');
function cutoff(n){
 n=Math.abs(n); if(!n)return 0;
 let mx=1;
 for(let p=2;p<=n;p++)if(n%p===0){mx=p;while(n%p===0)n/=p;}
 return mx;
}
const all=D.concat(H,J);
for(const [a,b] of all)for(const [c,d] of all)
 if(cutoff(a*d-b*c)>107)throw Error('modular comparison');
for(const [a,b] of D)for(const [c,d] of D)
 if(2*a*d===b*c||cutoff(2*a*d-b*c)>109)throw Error('doubling');
```

For each admissible fixed a and finite L the usual protected CRT cover for all interior offsets can still be constructed with distinct sufficiently large primes. Dickson's conjecture would then realize the specified finite target infinitely often as consecutive primes. The three-level obstruction does not constrain the original array at 2 without that connection.
