# Exact Pollock corner quasiperiod for every fixed modulus

Extend [Parmenides's seven-adic period](https://github.com/eliottcassidy2000/abstract-structures/blob/2fe40eb8eeb5ff8af97927758a46a564d1266e32/concepts/pollock-local-vs-global/corner-ray-seven-adic-linear-quasiperiod.md) from one prime to an arbitrary divisibility filter M|Q, including inert and ramified primes. Write M=∏p^e_p. In the cumulative count of affine corner rays with slope at most 2B, after the persistent reflection quotient, the **linear coefficient** has exact least period
```
2^max(0,ceil((e₂−2)/2)) · 7^(1+max(0,ceil((e₇−1)/2)))
 · ∏_(p≠2,7) p^ceil(e_p/2).
```
This holds at each fixed center residue relevant to the filter. In particular one factor of 7 persists even when 7 does not divide M; primes other than 2 and 7 buy one new period digit for each two filter digits. This is not the period of the entire quasipolynomial, which also has a periodic constant term, or a count of targets at a single bounded center.

## Local slope counts

Let r,s be positive same-parity wall distances, omitting the usual diagonal. Put L=r+9s=2m. The norm Q=(a−r)²+3(3a−s)² satisfies
```
Q=28a²−2aL+L²−18Ls+84s²,
28Q=(28a−L)²+3(3L−28s)².
```
Let H_p(m) count s modulo p^e satisfying p^e|Q. For any odd p≠7, the change from s to Y=3L−28s is invertible. In the second identity take X=28a−L; its valuation at odd p equals v_p(14a−m).

* Split p other than 7: −3 is a nonzero square, so for v_p(X)=d there are p^floor(e/2) roots when e≤2d, and 2p^d otherwise. This is a function precisely of m modulo p^ceil(e/2); at one unit below saturation the values differ.
* Inert odd p: v_p(X²+3Y²)=2 min(v_p(X),v_p(Y)), with no cancellation. Thus H_p is p^floor(e/2) on m≡14a mod p^ceil(e/2) and zero otherwise.
* At p=3: the summands have valuations of opposite parity, so cancellation is impossible. The required valuations of X,Y are at least ceil(e/2), floor(e/2), respectively. Thus H_3 is 3^ceil(e/2) on m≡14a mod 3^ceil(e/2), and zero otherwise.
* At p=2 write 7Q=(14a−m)²+3(3m−14s)². The Eisenstein integer with these two coordinates divided by two has coefficients 7a+m−7s and 3m−14s in the basis 1,ω with √−3=1+2ω. Its norm is 7Q/4. Since 2 is inert, put j=max(0,ceil((e−2)/2)). The filter is exactly divisibility of both coefficients by 2^j. Elimination gives m≡14a mod 2^j and then one residue of s modulo 2^j. This contributes least period 2^j.
* At 7 the [seven-adic proof](https://github.com/eliottcassidy2000/abstract-structures/blob/2fe40eb8eeb5ff8af97927758a46a564d1266e32/concepts/pollock-local-vs-global/corner-ray-seven-adic-linear-quasiperiod.md) gives the exceptional period. On the zero slope class mod 7 the reflection reduces the leading shell factor by 27/28; on other classes, H_7=1 if e≥1. At 7|m and e≥1, H_7≥7, so the unit and zero classes cannot agree. At e=0 the factor 27/28 alone separates the classes, giving period 7.

## Independence of the periods

For fixed slope, s runs in an interval of length L/9+O(1). When 7 divides the slope, the overlap of the reflected labels subtracts L/252 to leading order; the reflection preserves Q exactly, so this correction uses the same s-density for the entire modulus, including inert filters. CRT gives the leading shell coefficient as a constant times the product of the normalized H_p and the seven-reflection factor. The individual prime-power periods are coprime. To test removal of a prime p from their product T, translate m by T/p: all other factors stay fixed. Choose nonzero residues for those factors by CRT, and pick an m where the p-factor changes. This proves no prime factor can be removed from T. Inert filters can introduce zeros, but none is identically zero, so they do not break this argument. Floor errors in each shell are periodic, and the leading shell coefficient differs from the cyclic difference of the cumulative linear coefficient only by a constant. Those two periodic sequences have the same least period. This is the same shell-summation step used in the seven-adic note.

```js
const Q=(a,m,s)=>28*a*a-4*a*m+4*m*m-36*m*s+84*s*s;
const v=(m,p,cap)=>{if(m===0)return cap;let e=0;while(m%p===0&&e<cap){e++;m/=p;}return e;};
function count(p,e,a,m){
 const q=p**e;
 if(p===2){const j=Math.max(0,Math.ceil((e-2)/2));return (m-14*a)%2**j?0:q/2**j;}
 if(p===7){if(m%7)return 1;const n=e-1,d=v(2*m/7-4*a,7,n+1);return 7*(n<=2*d?7**Math.floor(n/2):2*7**d);}
 const j=Math.ceil(e/2);
 if(p===3)return (m-14*a)%p**j?0:p**j;
 if(p%3===2)return (m-14*a)%p**j?0:p**Math.floor(e/2);
 const d=v(m-14*a,p,e+1);
 return e<=2*d?p**Math.floor(e/2):2*p**d;
}
for(const [p,E] of [[2,7],[3,4],[5,3],[7,3],[11,2],[13,2],[19,2]])
 for(let e=1;e<=E;e++)for(const a of [0,3,22]){
  const q=p**e;
  for(let m=0;m<q;m++){let z=0;for(let s=0;s<q;s++)if(Q(a,m,s)%q===0)z++;
   if(z!==count(p,e,a,m))throw Error([p,e,a,m,z,count(p,e,a,m)]);
  }
 }
```

The [unfiltered corner rays](https://github.com/eliottcassidy2000/abstract-structures/blob/f0665f6caa3112b2bf11ebb44568eb161bc51ff4/concepts/pollock-local-vs-global/corner-ray-generating-function.md) distinguish the full period from the linear one. The [prime-seven deletion densities](https://github.com/eliottcassidy2000/math/blob/4655dc22788ef211704a11e6b7c1a9bfd93403ca/research/shannon-pollock-prime-seven-reflection-density.md) are averages over slopes, whereas this retains the slope phases. The [prime-power center fibers](https://github.com/eliottcassidy2000/math/blob/008276a470e655f5580380a5c17766419729a1a5/research/erdos-pollock-bare-target-prime-power-fibers.md) count a different fiber of the same chart. Neither the local periods nor these archives imply global target coverage.
