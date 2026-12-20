# Five full triangular arms are possible with unequal turns

Set the first turn J=4. Let the second and third upper turns be K>4, with K≡1 modulo the product of the odd primes through 107, and set H=K+2. Use the half-gap word
```
H, 1,2,3,4,3,2,1, 2,...,K, K−1,...,1, 2,...,K .
```
This offset tuple is **admissible at every prime**, and its absolute-difference apex is H−2 at depth **3H−2**. It answers the short-first-arm case left open by the [partial unequal-arm obstruction](https://github.com/eliottcassidy2000/math/blob/f667e5e36ddc3bf6dfaa16d371bf755ef44fff8a/research/weil-gilbreath-inert-cutoff-partial-unequal-fifth-arm.md) and contrasts with the [exact four-arm limit when all turns are equal](https://github.com/eliottcassidy2000/math/blob/f62912fb6eeb7a160a0dee68e1e1754bff802835/research/erdos-gilbreath-five-equal-ramps-mod-five-obstruction.md). It does not beat the earlier four-arm depth-per-cap ratio, and does not establish a consecutive-prime realization.

## The short prefix spends only nine residues

Write t for an offset in half-gap units, D=J²−1=15 and E=K²−1. Anchor at H+D and let z=8(t−H−D)+1. The last three arms are contained in the square images with discriminants z, C−z and z−8E, where C=8K²+2. The first two arms have just eight distinct coordinates
```
z = −119, −111, −95, −71, −39, 9, 1, −15,
```
obtained from T_i=i(i+1)/2 for i=0,...,4 and 16−T_i for i=0,...,3, before anchoring at D. The initial offset t=0 can cost one more coordinate.

For p≥109, test the three long-arm discriminants jointly for nonsquareness. In good reduction the [elliptic-trace and Hasse count](https://github.com/eliottcassidy2000/math/blob/b8b539c576bca7f39d38ee44676fc87d7772d331/research/shannon-gilbreath-elliptic-trace-joint-ramp-phase.md) guarantees at least (p−15−2√p)/8>9 phases. The only opposite-slope collisions would require p|C or p|C−8E=10. A divisor of C at this size has (2K)²=−1 mod p, so such a collision is compatible: both tests coincide since −1 is square. Equal-slope collisions also coalesce. The resulting two-test count is at least (p−5)/4>9, by the elementary two-root character expansion. The prefix and origin cannot use every phase.

For each odd p≤107 the chosen progression gives E=0, C=10, and the origin has coordinate −143. The two-test wheel with that origin and the eight short coordinates removed is nonempty. Here is the complete check (prime 2 is automatic because the full gaps are twice the half-gaps):
```js
const P=[], mod=(x,p)=>(x%p+p)%p;
for(let p=3;p<=107;p+=2)if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
const removed=[-119,-111,-95,-71,-39,9,1,-15,-143];
for(const p of P){
 const sq=new Set(Array.from({length:p},(_,i)=>i*i%p));
 let good=false;
 for(let z=0;z<p;z++)
   if(!sq.has(z)&&!sq.has(mod(10-z,p))&&!removed.some(r=>mod(r,p)===z))good=true;
 if(!good)throw Error("wheel "+p);
}
```
For the apex, after the first half-gap every neighboring difference is 1. Row one is (H−1,1,...,1), row two is (H−2,0,...,0), and all further rows keep H−2 in the first slot. There are 3K+5 half-gaps, giving depth 3K+4=3H−2. Thus the short turn breaks the equal-turn obstruction by replacing two saturated quadratic images with a finite set of named offsets, without weakening the near-top apex.
