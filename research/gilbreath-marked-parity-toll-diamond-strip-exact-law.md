# Exact toll law on a strip of marked Young diamonds

The [marked-source toll theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/ec6e21118036e0b2221d97193ab8b82c11667f8c) gives a step-two spectrum for all paths to one source. In the fair independent top-parity model, a particularly simple source-preserving family has a complete stochastic solution: pack m disjoint two-step endpoint exchanges, each allowing LR or RL. The marked source is the middle of the full depth-2m cone. Adjacent exchanges share endpoint cells but can be chosen independently. On this family the expected **minimum toll is 3m/4**, or three eighths per step. The full minimum-toll distribution is a two-state transfer, not a model with independently initialized routes.

## One marked diamond

Fix the LR choice in every diamond as a reference path. The parities along this one path, including its source, are independent fair bits: each sibling parity introduces a fresh top input with coefficient one, and the change from source plus successive sibling bits to successive cell bits is triangular and invertible.

Write a,b,c for the parity at the first, reference middle and last cell of one two-step diamond, from the source towards the apex. The other middle parity is b+c over F₂, since the two middles are the parents of c. The two tolls are sums of consecutive XORs along their chosen route. On the diamond the optimized toll X is therefore
```
a != c :       X=1;
a=c=1 :       X=0;
a=c=0 :       X=0 or 2 with equal probabilities.
```
If the last two equal values are odd we can choose the odd middle, and if both are even the alternate middle has the same parity as the reference. Since both routes have the same endpoints, choices on other diamonds cannot affect these local minima. This proves that optimizing the whole marked swap cube is exactly summing the X's. For an arbitrary route outside this cube no assertion of optimality is made.

## Exact generating function and moments

Let z mark toll. With independent fair endpoint bits the transition matrix, including the probability 1/2 of the next endpoint, is
```
T(z) = (1/2) [[ (1+z²)/2, z ],
              [ z,        1 ]].
G_m(z) = (1/2,1/2) T(z)^m (1,1)^T.
```
With a prescribed apex parity c, replace the last vector by its c-th coordinate vector and divide by the endpoint probability 1/2. This keeps the even/odd target conditioning explicit. For the unconditional law EX=3/4 and EX²=1. Adjacent diamonds share just one endpoint; conditioned on it their means are 1 when it is 0 and 1/2 when it is 1. Hence their covariance is 1/16, while diamonds at distance at least two are independent. The total variance is (9m−2)/16 for m≥1.

Local exchanges beat the fixed-reference mean m by m/4. Equivalently, an odd-odd diamond saves two units precisely when the reference middle is even, a probability of 1/8. This makes a strict test of any model that prices a route before charging its locally available alternatives. It complements the [edge-source union bound](https://github.com/eliottcassidy2000/abstract-structures/commit/629d272d6174354a0f0c3c14078d023ce22a80), which controls a different region. Neither fair parity nor these optimized tolls supply actual prime comparison magnitudes.

## Finite replay of the moments

```js
for(let m=1;m<=8;m++){
 let n=1<<(2*m+1),s=0,ss=0;
 for(let x=0;x<n;x++){
  let t=0;
  for(let i=0;i<m;i++){
   const a=(x>>(2*i))&1,b=(x>>(2*i+1))&1,c=(x>>(2*i+2))&1;
   const f=u=>(a^u)+(u^c);
   t+=Math.min(f(b),f(b^c));
  }
  s+=t;ss+=t*t;
 }
 if(4*s!==3*m*n || 16*ss*n-16*s*s!==(9*m-2)*n*n)throw Error(m);
}
```
