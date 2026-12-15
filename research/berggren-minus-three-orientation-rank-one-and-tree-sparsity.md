# The −3 Berggren orientation has rank one but zero tree density

The [local twist classification](https://github.com/eliottcassidy2000/math/blob/8eeaae71cee5b47ecb2c1dbf6cd0d39685ba22dc/research/berggren-orientation-local-twist-classification-mod40.md) gives positive ternary density for the −3 twist. Euler's [prescribed-cylinder construction](https://github.com/eliottcassidy2000/math/blob/b9b6371c7c5ff47e7401df9ae210b63ab5db1945/research/berggren-orientation-global-twists-with-prescribed-parent-cylinders.md) varies the twist. Keeping this single twist fixed gives a different exact conclusion: **it has infinitely many primitive Berggren parents in every finite neighborhood of t=2, but at most O(√d) throughout all levels up to depth d.**

## Rank calculation

For Q(t)=3t⁴−16t³+30t²−32t+27, the fixed −3 curve is y²=3Q(t); it has (t,y)=(2,3). Hence it is isomorphic to its Jacobian after choosing that point. By the [binary-quartic calculation](https://github.com/eliottcassidy2000/math/blob/4579a7f97cdd9c83a48fef912de78f41611bbbd4/research/berggren-parent-orientation-elliptic-curve-and-crt-count.md) and quadratic twisting, shift the Jacobian coordinate by 3 to use
```
E: y²=x(x−3)(x+12).
```
At good primes 7 and 11 its reductions have 12 and 16 points, so its rational torsion has order at most 4. It has the full rational two-torsion, hence that is the torsion group. In particular (−2,10) is infinite order.

The full-two-torsion Kummer map on E(Q)/2E(Q) is the pair of classes (x,x−3), with the usual values at the roots from the product of the other factors. The first class is supported only at 2 and 3, since only these primes divide differences from the first root; the second is supported only at 3 and 5. At a negative local valuation of x all factors have the same valuation and their product forces it to be even. At an integral x a prime dividing just one factor cannot divide it oddly. At infinity the two real signs agree. Thus there are only 32 initial class pairs, both signs chosen together. The 2-adic check alone leaves eight:
```
(1,1), (2,15), (3,5), (6,3),
(−1,−3), (−2,−5), (−3,−15), (−6,−1).
```
It suffices to check x mod 256 outside the three root balls mod 64: each factor then has valuation <6 and its odd part mod 8 is known. Inside one of those root balls the other two factors have their root-value classes, and the square product forces the remaining class. Values with x of negative 2-adic valuation contribute only (1,1), since all three have the same square class and their product is square. The complete finite 2-adic check is below. The injective Kummer map bounds the rank by one using Mordell–Weil, and (−2,10) gives rank at least one. Thus the rank is exactly one.

## Infinitely often, but sparse

In any finite product of real and p-adic neighborhoods of the identity of E, some arbitrarily large multiples of a nontorsion point approach the identity: E is proper and these local groups are compact, so differences of two sufficiently close multiples give returns. Translate those returns to (2,3) on the quartic. Restrict at the real place to t>1 and at 2 to t integral and even. The resulting reduced numerator and denominator are of opposite parity and hence actual primitive Berggren parents. The parameter map is finite of degree two, so infinitely many returning curve points give infinitely many distinct parents. All finite congruence conditions around this parent can be kept concurrently.

For the bound, every Berggren step sends max(m,n) to at most 3 max(m,n); hence parameter logarithmic heights up to depth d are O(d). The quartic equation bounds the ordinate height by O(h(t)+1). Under an isomorphism with E, the elliptic x-coordinate is a rational expression in these two coordinates, so its logarithmic height, hence canonical height, is O(d) off finitely many fixed exceptions. On the rank-one Mordell–Weil group the height is a positive quadratic form, so there are O(√d) candidate points, and at most that many parents. More generally any fixed rationally soluble twist of rank r contributes O(d^(r/2)) parents through depth d. Compare with 3^d distinct parents at level d. Here the local split density does not approximate global rational solubility, even for a globally pointed twist of positive rank. See [Silverman, The Arithmetic of Elliptic Curves](https://www.math.brown.edu/johsilve/AECHome.html) for the height and descent facts.

```js
const roots=[0,3,-12];
const sq=x=>{let v=0;while(x%2===0){x/=2;v^=1}return [v,(x%8+8)%8];};
const mul=(u,v)=>[u[0]^v[0],u[1]*v[1]%8];
function key(a,b){return a.join(',')+';'+b.join(',');}
const local=new Set([key([0,1],[0,1])]);
for(let x=0;x<256;x++){
 if(roots.some(r=>(x-r)%64===0))continue;
 const z=roots.map(r=>sq(x-r)),w=mul(mul(z[0],z[1]),z[2]);
 if(w[0]===0&&w[1]===1)local.add(key(z[0],z[1]));
}
for(let i=0;i<3;i++){
 const z=roots.map((r,j)=>i===j?null:sq(roots[i]-r));
 z[i]=mul(z[(i+1)%3],z[(i+2)%3]);local.add(key(z[0],z[1]));
}
const out=[];
for(const s of [1,-1])for(const a of [1,2,3,6])for(const b of [1,3,5,15]){
 if(local.has(key(sq(s*a),sq(s*b))))out.push([s*a,s*b]);
}
if(JSON.stringify(out)!==JSON.stringify([[1,1],[2,15],[3,5],[6,3],[-1,-3],[-2,-5],[-3,-15],[-6,-1]]))throw Error(out);
```
