# Flatten the joint Pascal seam before charging rank

The [low Boolean mask](https://github.com/eliottcassidy2000/math/blob/e907dbabb81dde8ded169a42498cc6ab67d349ca/research/gilbreath-prime2-hall-boolean-submask-endpoint-support.md) and [two-sided endpoint network](https://github.com/eliottcassidy2000/math/blob/e3e698125a449421d668e5994583d67a40a8ddea/research/gilbreath-prime2-two-sided-submask-seam-matrix.md) can be computed by **one flattened Pascal mask per endpoint**. The arithmetic operations commute before the carry is split. In particular, after dropping the two common low boundary columns the matrix needs **3,933**, not 3,931, rank: the filter kills the shared ternary remainder exactly on the retained columns, so it need not be budgeted separately.

## The flat joint mask

Use the physical stride Q=2P, P a power of two, with sample index x=Qq+v, 0≤v<P. An unreflected ternary endpoint is A_D(x+c) where A_d(x)=[z^d](1+z)^x/(1+z+z²). Allow c to be negative. Take K forward differences in the high direction, then the finite Newton transform on both high and low coordinates. The resulting value at high index t and low index u is exactly
```
A_(D−Q(K+t)−u)(c).
```
Indeed the high difference operator is multiplication by z^Q in coefficient space: (1+z)^Q−1=z^Q over F₂. The low difference multiplies by z. The rectangle can have half its potential low slots missing, as in the actual stride-two ribbon: the two finite differences still occur along its present axes and obey the same identity.

Apply 1+E+E² in the low transformed coordinate, cyclically so it is invertible. At retained indices 0≤u≤P−3 all three reads are physical. The result is
```
binom(c, E0−Qt−u) mod 2,       E0=D−QK.
```
It follows by multiplying out the denominator. This is a **single exact joint mask**: the integer E0−Qt−u must be nonnegative and a submask of c in a dyadic representative longer than the largest index read. All endpoint contributions add by XOR directly in these physical row and column coordinates. No formal high-label count and no separate remainder direction remains in this projection.

## Rank and the borrow boundary

Write E0=Qd+e and c=Qs+a with 0≤e,a<Q. The same mask immediately splits into at most two exact Cartesian rectangles of submask supports:
```
u≤e: binom(s,d−t)   binom(a,e−u)
u>e: binom(s,d−t−1) binom(a,Q+e−u).
```
This recovers the two-layer carry pictures. If e≥P−2 there is no second rectangle. If a<P the second is empty even when u>e, since Q+e−u>P. If e=r<P and a=P+c0 the second can only reach u≥P+r−c0. This is the [low carry threshold](https://github.com/eliottcassidy2000/math/blob/5374f014ddfdc011af898afc291cb170dc0b41cf/research/gilbreath-prime2-ternary-endpoint-low-carry-pricing.md) in its filtered index convention. Each Cartesian term supports at most one unit-capacity intermediate node in a Hall test. Combining identical row vectors or XOR-cancelling their low vectors can tighten it further.

For the calibrated actual terminal collar, the free-cluster contribution must have at least 3,935 rank after the high cut and before the low filter. The finite Newton transforms and cyclic low filter are invertible. Discarding the final two low columns loses at most two. Therefore the **sum of the flat joint masks itself** must have rank at least **3,933**, without adding a ternary remainder term. In particular a necessary test is a flow of that size through the exact Cartesian split, or a matching of that size in the physical matrix after XOR. The latter matching is still only necessary; the stronger direct test is the GF(2) rank.

## Independent short replay

```js
const b=(x,k)=>k<0?0:Number((BigInt(x)&BigInt(k))===BigInt(k));
function A(c,k){
 let a=0;for(let i=0;i<=k;i++)if((k-i)%3!==2)a^=b(c,i);return a;
}
for(let P of [4,8,16])for(let D=0;D<80;D++)for(let c=-8;c<18;c++){
 const Q=2*P,K=1;
 for(let t=0;t<3;t++)for(let u=0;u<P-2;u++){
  let observed=0;
  for(let z=0;z<3;z++)for(let i=0;i<=K+t;i++)if(b(K+t,i))
   for(let v=0;v<=u+z;v++)if(b(u+z,v))observed^=A(Q*i+v+c,D);
  if(observed!==b(c,D-Q*(K+t)-u))throw Error(JSON.stringify([P,D,c,t,u]));
 }
}
```

The archive transfers are the [finite field Newton frame](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd), the [K4 wired comparison rather than independent marginals](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb), and the [Ferrers guarded ternary allocation](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b). This is an exact simplification of the necessary seam test, not a proof that every candidate route fails on the primes.
