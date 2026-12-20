# Exact small-wheel gate for every single-seam deficit

[Euclid's generalized single seam](https://github.com/eliottcassidy2000/abstract-structures/blob/5d8c894093580bb361826ee65cb21d862a328bdf/abstract-concepts/gilbreath-one-jump-ramps-arbitrary-integral-deficit.md) gives sufficient cap classes for any positive integer deficit d from the top height H−1. The [same-slope count for the unit seam](https://github.com/eliottcassidy2000/math/blob/9f662a0153f98cca05fc6842bf12cd702c859989/research/weil-gilbreath-single-seam-exact-mod15-nested-wheel.md) gives an exact gate for arbitrary d. Let B≥4 be a power of two and H>2(B+d). The longest word
```
H−B,…,H, d,d+1,…,d+B−1
```
is all-prime-admissible **if and only if**
```
(H−d+1)(H+d) = 0 mod 3,
(H−d+1)(H+d) ∈ {0,1,4} mod 5.
```
Thus the roots modulo 15 are sufficient but can miss legal cap classes. For example d≡3 mod 15 has ten classes rather than two, while the sparsest cases have three classes. Checking the 15 possible deficits modulo 15 shows the largest cyclic gap between successive legal H classes is 9, attained when d≡5 or 11. For every d one can choose 2(B+d)<H≤2(B+d)+9. A common admissible origin on the longest word works at every prefix depth B<n≤2B, with apex H−d−1 and smaller endpoint distance min(B,d+n−B−1).

For the proof, in half-gap coordinates anchored after H the complete left and right quadratic images have discriminants (2H+1)^2+8y and (2d−1)^2+8y. Their difference is A=4(H−d+1)(H+d). At p≥7 at least one residue is missing from both complete images, by the explicit same-slope count. At p=3 an omitted residue is equivalent to A=0 mod 3; at p=5 it is equivalent to A being a square including zero. Since both finite arms cover the complete quadratic images for p=3 and p=5, both conditions are necessary. Remaining primes are automatic by parity or cardinality. The apex follows by subtracting the common 1 from the first difference row and keeping the sole Lucas mark at position B. The endpoint formula follows directly from H>2(B+d).

Direct replay:
```js
const isP=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2};
const mod=(x,p)=>((x%p)+p)%p;
function legal(H,d,p){
 const A=(H-d+1)*(H+d);
 return p===3?A%3===0:p===5?[0,1,4].includes(mod(A,5)):true;
}
let checks=0,maxHole=0;
for(let d=1;d<=15;d++){
 const R=Array.from({length:15},(_,h)=>h).filter(h=>legal(h,d,3)&&legal(h,d,5));
 for(let i=0;i<R.length;i++)maxHole=Math.max(maxHole,mod(R[(i+1)%R.length]-R[i]-1,15)+1);
}
for(let B=4;B<=64;B*=2)for(let d=1;d<=15;d++)
for(let H=2*B+2*d+1;H<=2*B+2*d+15;H++)for(let p=3;p<=2*B+1;p+=2){
 if(!isP(p))continue;
 const S=new Set;
 for(let j=0;j<=B+1;j++)S.add(mod(-j*H+j*(j-1)/2,p));
 for(let j=0;j<=B;j++)S.add(mod(j*d+j*(j-1)/2,p));
 if((S.size<p)!==legal(H,d,p))throw Error([B,d,H,p]);
 checks++;
}
if(checks!==14850||maxHole!==9)throw Error("coverage");
```
No actual consecutive-prime start is claimed.
