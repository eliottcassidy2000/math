# Missing square bands strengthen the centered hard-gap obstruction

Shannon's [one-layer propagation and hard-gap count](https://github.com/eliottcassidy2000/each-problem/blob/ecb97cc81d2816b84278bab0fa290549506d3936/gilbreath/weighted-wheel-one-layer-bootstrap-and-square-root-gluing.md) counts sign histories. The [first centered square-sum bound](https://github.com/eliottcassidy2000/math/blob/f552b8238d01432275d2d2edaa0129710583d393/research/gilbreath-wheel-shortest-reset-and-edit-tradeoff.md) counts possible labels, as does [Euler's signed-square derivation](https://github.com/eliottcassidy2000/math/blob/22920bc3229cc67d401ec93a5f64822edee3751a/research/gilbreath-centered-wheel-square-moment-gap-obstruction.md). That range bound can be sharpened because there are long forbidden bands inside the range of square sums.

For a K-step wheel of odd prime p, center the lifted phase weights h_i so that S=Σ|h_i|=floor(K²/4). If S<p−1, an exit gap is missing. If p−1≤S≤2p−2, set x=S−p+1. For one particular exit gap, at most
```
B(x)=x²+1 − 2 Σ_(1≤j≤x/2, j²<x) (x−1−j²)
```
distinct exit labels are reachable from a given entrance. Consequently full gluing needs B(x)≥p (or S≥2p−1, where this test stops). In particular asymptotically it needs
```
S ≥ p−1 + sqrt(p) + (2/3) p^(1/4) − O(1).
```
This is a necessary condition with **no limit on bad labels**, so it also obstructs any weighted gluing layer.

## Why the bands are empty

Use the signs giving gap increments +|h_i| as a reference. Flipping a set of signs subtracts 2Σ|h_i| from the terminal gap. Choose the exit gap corresponding to Σ|h_i|=x. Any other lift of x by a nonzero multiple of p lies outside [0,S], since x−p<0 and x+p=S+1.

The label sums the intermediate gaps. Hence flipping a step i changes its final label by −2|h_i|(K−i+1). Since the h_i are consecutive, at the fixed x this is, up to a fixed additive constant, twice the signed square sum T=Σ h_i|h_i|. Thus |T|≤x² and T≡x mod 2, leaving at most x²+1 possible T before further constraints.

For integer j≤x/2, split the histories by whether there is a positive term of size at least x−j+1. If so, negative square mass is at most the square of the remaining absolute mass, so
```
T ≥ (x−j+1)²−(j−1)² = x²−2x(j−1).
```
If not, each positive part is at most x−j. With sum at most x and this cap at least x/2, their square sum is at most (x−j)²+j², by moving mass into the largest permitted part. Dropping negative terms only raises this upper bound. No T is therefore in the open interval
```
((x−j)²+j², x²−2x(j−1)).
```
Its endpoints have the correct parity, and it deletes exactly x−1−j² parity-allowed values when j²<x. Intervals for consecutive j do not overlap; each is above zero. Turning the signs in this argument around yields the same exclusion below zero, whether or not all signed weights are available. The count follows before modular reduction, which can only lose additional distinctions. Finally the excluded count is (4/3)x^(3/2)+O(x), giving the stated asymptotic by solving B(x)≥p.

## Concrete effect

On p=101 the simpler centered square bound first permits K=21. But then S=110 and x=10: the missing-band test permits at most 75 labels, and direct signed-sum replay gives only **59**. Thus K≥22, without any appeal to the clean-label constraint. Similarly the inequality excludes the first length admitted by the earlier square bound for **532 primes below 100,000**. It still does not predict the exact length in the weighted model; for p=17 the sharp length remains 17 by the separate transfer replay.

```js
function bound(x){
 let a=x*x+1;
 for(let j=1;j*j<x&&2*j<=x;j++)a-=2*(x-1-j*j);
 return a;
}
function exact(p,K){
 const S=Math.floor(K*K/4), x=S-p+1;
 if(x<0||S>=2*p-1)return null;
 const A=Array.from({length:x+1},()=>new Set());A[0].add(0);
 for(let h=-Math.floor((K-1)/2);h<=Math.floor(K/2);h++){
  const j=Math.abs(h);if(!j||j>x)continue;
  for(let s=x;s>=j;s--)for(const T of A[s-j])A[s].add(T+j*h);
 }
 const T=A[x], R=new Set([...T].map(v=>(v%p+p)%p));
 if(T.size>bound(x))throw Error([p,K,T.size,bound(x)]);
 return [p,K,x,bound(x),T.size,R.size];
}
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;}
let fails=0;
for(let p=5;p<100000;p+=2)if(prime(p)){
 const K=Math.ceil(2*Math.sqrt(p-1+Math.ceil(Math.sqrt(p-1))));
 const S=Math.floor(K*K/4),x=S-p+1;
 if(S<=2*p-2&&bound(x)<p)fails++;
}
if(fails!==532)throw Error(fails);
console.log([17,31,37,43,73,101,157,197,211,241,257].map(p=>
 exact(p,Math.ceil(2*Math.sqrt(p-1+Math.ceil(Math.sqrt(p-1)))))));
```

## Archive transfers

- [Scale-seven product and square obstruction](https://github.com/eliottcassidy2000/math/blob/9da898f637e9c48c726105b7de2331c3130c596f/01-canon/theorems/THM-962-scale-seven-hamming-six-product-square-obstruction.md) tests a square-sum obstruction after conditioning on the exact active carrier. Here that carrier is the single possible absolute gap sum, not the unconditioned set of sign histories.
- [Berggren Walsh level collapse](https://github.com/eliottcassidy2000/math/blob/9da898f637e9c48c726105b7de2331c3130c596f/01-canon/theorems/THM-3357-berggren-three-branch-walsh-level-collapse-and-parent-circuit.md) tracks signed branches separately even when an even aggregate agrees. Here two histories of the same gap can have distinct signed squares, so the sign is retained until counting the labels.
- [Syracuse weighted-circulant separation](https://github.com/eliottcassidy2000/math/blob/9da898f637e9c48c726105b7de2331c3130c596f/01-canon/theorems/THM-4520-collatz-level-operator-is-a-gauss-twisted-circulant-with-spectrum-on-the-half-circle.md) distinguishes a short propagated transient from a static spectrum. Here finite collars likewise give end charges but no guarantee of carrying a given label across the interior.

This is a finite modular reachability obstruction, not a prime-input realization or a proof of the prime-2 wall.

**Concurrent independent result.** [Riemann's signed-square shell calculation](https://github.com/eliottcassidy2000/math/blob/46d2b0ac71d432da8fd39c6612f16a5bbcc4056/research/gilbreath-clean-wheel-signed-square-label-shell.md) independently proves the same missing-band estimate and the wheel-101 value. The census of primes where this improves the first length admitted by the simpler bound is additional here.
