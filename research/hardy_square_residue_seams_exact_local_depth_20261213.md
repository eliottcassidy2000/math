# Exact local square-residue seams beyond the first lift

The [two-contact atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/ff2be7a7f5049b4c24998ebe6dd91d3cdbab1e29/abstract-concepts/two-square-contacts-and-singular-residue-seams.md) gives a first-lift obstruction; the [periodic-seam quotient card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/matrix-tournament/periodic-seam-quotients-and-coupled-cycles.md) says to retain the full edge-dependent precision before testing global registration. The following exact local transfer combines the two. It includes dyadic moduli.

Fix p prime, k≥1, an arbitrary finite simple graph, vertex marks a_v modulo p^k, and **nonzero** edge root marks r_e modulo p^k. We ask only for p-adic x_v,z_e with x_v≡a_v, z_e≡r_e, and x_u+x_v=z_e² on every specified edge. There is no real ordering, rational density, or nonedge-exclusion requirement here.

For s_e=v_p(r_e)<k define
```
d_e = k+s_e                         (p odd)
d_e = 2s_e+max(3,k−s_e+1)           (p=2).
```
Then there is a p-adic lift **if and only if** there are simultaneous x_v with their original vertex marks and x_u+x_v≡r_e² modulo p^(d_e) on each edge. Equivalently, check the edge equations modulo p^k first, then solve the signless incidence equations for the corrections y_v=(x_v−a_v)/p^k:
```
y_u+y_v = (r_e²−a_u−a_v)/p^k  (mod p^(d_e−k)).
```
For a finite integer test form the matrix with the signless vertex-edge incidence rows B, augmented by a diagonal column p^(d_e−k) for each edge. Compute its Smith divisibility against the right-hand side. An integer solution of the congruences is equivalent to a p-adic one, since all precision levels are finite. Thus `max_e d_e` is a sufficient modulus for the original simultaneous equations in this nonzero-mark regime.

**Square-image proof.** Divide a root by p^(s_e), then divide by its fixed unit representative. The possible normalized units are precisely 1+p^h Z_p with h=k−s_e. For p odd, squaring maps this set onto itself: lift the coefficient one digit at a time, since 2 is invertible modulo p. For p=2 and h≥2 its square image is 1+2^(h+1) Z_2. Start with the congruence modulo 2^(h+1); changing a candidate root by 2^j for j≥h changes its square by 2^(j+1) modulo 2^(j+2), so every next bit can be filled. For h=1 every odd square is 1 mod 8, and the h=2 case already fills that entire coset. Multiplying the image back by r_e² gives precisely r_e²+p^(d_e) Z_p. After choosing the vertex lifts, each edge root may therefore be chosen independently inside its promised mark.

**Delayed obstructions with no zero marks.** For a 4-cycle set alternating vertex marks 0 and r² with r=p^s, choose s≥1 and k=s+3, and use root marks (r+p^(k−1),r,r,r). Their square images first differ in digit d−1, where d is their common depth: the cross term has valuation k+s−1 for odd p and k+s for p=2, and the squared perturbation has strictly larger valuation. Through modulus p^(d−1) all four equations can hold with the alternating vertex values 0 and r², using the named root representatives. At modulus p^d their alternating sum is nonzero, impossible for vertex sums on an even cycle. The failed modulus lies s digits above the original mark for odd p and s+1 digits above it for p=2. For example modulo 16, alternating marks 0,4 and roots (10,2,2,2) lift modulo 32 but not 64: the squares there are 36,4,4,4. The extra check cannot be replaced by any fixed number of digits independent of valuation.

When a root mark is zero modulo p^k, its square image is p^(2k) times the set of p-adic squares, not a single additive coset. This is exactly why the nonzero theorem does not absorb all singular instances or supply a global positive square-sum realization.

## Replay
```js

function v(n,p){let s=0;while(n%p===0){n/=p;s++;}return s;}
function depth(p,k,s){return p===2?2*s+Math.max(3,k-s+1):k+s;}
let tests=0;
for(const p of [2,3,5])for(let k=1;k<=3;k++){
 const m=p**k;
 for(let r=1;r<m;r++){
   const d=depth(p,k,v(r,p)), M=p**(d+1), D=p**d;
   const seen=new Set();
   for(let z=r;z<M;z+=m)seen.add(z*z%M);
   if(seen.size!==p||[...seen].some(x=>x%D!==(r*r)%D))
     throw Error("square-image coset");
   tests++;
 }
}
const val=(n,p)=>{let j=0;while(n%p===0n){n/=p;j++;}return j;};
for(const p of [2n,3n,5n,7n])for(let s=1;s<=20;s++){
 const k=s+3, r=p**BigInt(s), q=r+p**BigInt(k-1);
 const d=depth(Number(p),k,s);
 if(val(q*q-r*r,p)!==d-1)throw Error("delayed discrepancy");
}

```
