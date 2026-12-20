# The single-seam dyadic ramp has an exact mod-15 cap test

[Lagrange's nested single-seam ramp](https://github.com/eliottcassidy2000/math/blob/0efe1370c095259a69cad966dd1493d540bbc1f0/research/lagrange-gilbreath-primorial-nested-dyadic-ramps.md) was built with a primorial cap. Let B≥4 be a power of two and H>2B+2. The longest half-gap word
```
H−B, H−B+1, …, H, 1, 2, …, B
```
is all-prime-admissible **exactly when H mod 15 is one of 0,2,5,9,12,14**. Thus one can always take 2B+3≤H≤2B+6. The longest word and all of its prefixes at depths B<n≤2B have one common admissible start phase, with apex H−2 and endpoint score n−B. This is about admissibility, not occurrence at one actual consecutive-prime start.

Compare [Euclid's cycle-ramp mod-5 test](https://github.com/eliottcassidy2000/abstract-structures/blob/c5cc66a6f09b8bdb9d4d01975e13e70e71f3cc6f/abstract-concepts/gilbreath-cycle-ramp-only-mod5-obstruction.md) in the cap class H≡2 mod 3. The present result includes H≡0 and treats the whole nested block on a common start.

## Same-slope discriminants

Anchor the prime site immediately after H, using half-gap offsets. The two sets lie in the quadratic images
```
Q_L(j)=−jH+j(j−1)/2,        Q_R(j)=j(j+1)/2.
```
At an odd prime p, an offset y misses both *complete* images exactly when (2H+1)^2+8y and 1+8y are nonzero nonsquares. Their difference is A=4H(H+1). If A=0 there are (p−1)/2 misses. Otherwise, excluding the arguments 0 and −A and expanding the two nonsquare indicators gives exactly
```
(p−3+χ(A)+χ(−A))/4
```
misses. The correlation is −1 because the two linear arguments are distinct. At every p≥7 the count is positive: for p≡3 mod 4 the two single terms cancel and for p≡1 mod 4 each is at least −1. This suffices also when the two actual ramps realize only subsets of the complete images. Unlike the [opposite-slope two-low chart](https://github.com/eliottcassidy2000/math/blob/4f36103188faece6a839847d4ea1e55b88159335/research/weil-gilbreath-triangular-ramps-linear-cap-and-exact-wheel.md), vanishing of the shift cannot obstruct a large prime.

At p=3 a miss exists exactly for H≡0,2. At p=5 it exists exactly for H≡0,2,4. When B≥4 both actual quadratic ranges include representatives of every j mod 3 and mod 5, so the conditions are necessary. CRT gives the six classes. The largest spacing between successive legal classes mod 15 is four, proving the cap bound. The 2-wheel is automatic since full offsets are even, and primes greater than 2B+1 cannot be exhausted by the 2B+2 sites.

One omitted residue per prime on the longest word gives a common allowable start, and hence works on every shorter prefix as well. Equality of the *sets* of allowable phases across all prefixes is not needed or claimed. The apex follows from the single repeated Lucas mark in the pinned construction and is independent of the new cap choice.

## Direct replay

```js
let count=0;
const mod=(x,p)=>((x%p)+p)%p;
const prime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2};
for(let B=4;B<=256;B*=2)for(let H=2*B+3;H<=2*B+32;H++){
 let pass=true;
 for(let p=3;p<=2*B+1;p+=2){
  if(!prime(p))continue;
  const T=new Set;
  for(let j=0;j<=B+1;j++)T.add(mod(-j*H+j*(j-1)/2,p));
  for(let j=0;j<=B;j++)T.add(mod(j*(j+1)/2,p));
  const expected=p===3?H%3!==1:p===5?![1,3].includes(H%5):true;
  if((T.size<p)!==expected)throw Error([B,H,p]);
  pass&&=expected;count++;
 }
 if(pass!==[0,2,5,9,12,14].includes(H%15))throw Error([B,H]);
}
if(count!==6480)throw Error("coverage");
```
