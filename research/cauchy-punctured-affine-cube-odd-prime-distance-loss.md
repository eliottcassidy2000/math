# When puncturing the literal affine cube loses distance at an odd prime

The [punctured affine-cube constructions](https://github.com/eliottcassidy2000/math/blob/04acd93a83fb6143f02b95dfc0a0918daea91e20/research/gauss-rank-five-six-erasure-universal-affine-cube.md) use integer rows (1,x) for Boolean vertices x, and [Weil's unit-minor census](https://github.com/eliottcassidy2000/absolute-shtuka/blob/faad77ec6eed6d937e6cd2be840877c881fab026/research/weil-four-cube-unit-minors-and-binary-exceptions.md) identifies the exceptional binary bases on the four-cube. Here ask about the entire **distance after puncturing**, not just whether the surviving set spans. Distance over a field means the minimum support on the retained set of a nonzero affine functional. It controls how many further physical row erasures can be tolerated there.

**General safe range.** On an m-cube of N=2^m vertices, every puncture removing at most N/4 vertices has the same minimum distance over all primes as over F₂ in the sense that no odd prime lowers the binary guarantee.

**Exact four-cube classification.** Among retained sets that span mod 2, the only ones with smaller distance at an odd prime are the 16 coordinate flips of
```
S = {e1,e2,e3,e4,1111}
```
and the 16 flips of S∪{0000}. The offending prime is 3. Their binary/ternary distances are respectively (1,0) and (2,1). In particular at least **ten punctures** are necessary to lose any of the binary distance guarantee in the literal affine four-cube. The six-vertex case does span integrally before the extra erasure; its defect is in resilience, not its initial rank.

## General proof

For a nonconstant affine form over odd characteristic with at least three active coordinates, freeze the others. Two nonzero active coefficients produce four two-bit values, with at most one repeated value (unless the characteristic is two). The third coefficient is nonzero, so to obtain zero across the eight choices there are two distinct target values for that two-bit sum. Their total multiplicity is at most three. The form is therefore nonzero on at least 5N/8 vertices. After s punctures its support is at least 5N/8−s. A binary form and its affine complement give binary distance at most (N−s)/2, so s≤N/4 makes this odd-char support no smaller than the binary distance.

A one- or two-coordinate odd form has a zero set contained in a binary affine hyperplane, even after arbitrary puncturing. In the two-coordinate case at most two corners of the two-bit square vanish; either only one vanishes, or the two are opposite and are covered by a binary parity slice. A nonzero constant has no zeros. Such forms therefore do not lower distance at any puncture count.

## Four-cube proof without searching banks

A 5×5 affine Boolean minor has determinant of absolute value at most 3. Appending the constant column already gives a first column of ones; replace each other column by the first column minus twice it. The resulting sign matrix has determinant multiplied in absolute value by 16, and Hadamard's inequality bounds its absolute determinant by 5^(5/2)<64. Hence any surviving set with a binary unit-rank witness has an odd determinant 1 or 3, which excludes odd primes ≥5 even after the subsequent erasures.

At prime 3 every nonzero slope is ±1, so flipping coordinates makes all active slopes +1. With three active coordinates, the six-zero cases are weight one or two in those coordinates, contained in a binary parity slice; the remaining weight-0-or-3 slice is also in a binary hyperplane. With four active coordinates, the weight-two slice lies in a parity hyperplane and the other two slices are weight 1 or 4, or weight 0 or 3. Those are exactly S and its full complement. Thus the only potential loss is a ternary zero set S up to flips. Fewer than all five of its vertices never improve over binary: at least four retained vertices fit some binary hyperplane, because four points in affine four-space have affine span at most three.

Suppose all five vertices of S are retained. They are affinely independent over F₂. Adding one outside vertex x creates one affine binary relation; it involves all six iff the XOR of those six is zero, i.e. x=0000. If x is anything else, the relation misses a vertex and yields a five-element subset in a binary hyperplane (a relation on fewer than five vertices remains a relation on any five-set containing it). Hence any larger retained set, and any six-set with x≠0, has a binary hyperplane matching the five ternary zeros. The unique six-set above has binary distance two and exactly one nonzero evaluation under the ternary form summing its four coordinates and subtracting one, so its odd distance is one. S alone has binary distance one and ternary distance zero. The types each have 16 distinct coordinate flips: S has a unique vertex at Hamming distance three from every other; S+0 has a unique vertex of degree four at Hamming distance one. Either distinguished vertex prevents a nontrivial flip stabilizer.

## Replay

Enumerates every retained subset and all projective forms over F₂ and F₃. The two failure types account for the entire output.

```js
function test(m=4){
 const n=1<<m;const words=p=>{let A=[];for(let z=1;z<p**(m+1);z++){
  let a=Array.from({length:m+1},(_,i)=>Math.floor(z/p**i)%p);if(a.find(x=>x)!==1)continue;
  let mask=0;for(let x=0;x<n;x++)
   if(a.reduce((u,b,j)=>u+b*(j?x>>(j-1)&1:1),0)%p)mask|=1<<x;
  A.push({mask,a});
 }return A};
 const B=words(2),C=words(3);let N=1<<n;
 const pc=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
 const out={};
 for(let X=0;X<N;X++){
  const s=n-pc(X);
  const db=Math.min(...B.map(a=>pc(a.mask&X)));if(!db)continue;
  let w,dt=n;for(const a of C){const z=pc(a.mask&X);if(z<dt){dt=z;w=a;}}
  if(dt<db){out[s]??={count:0,X,db,dt,w};out[s].count++;}
 }return out;
}
console.log(test());
```
