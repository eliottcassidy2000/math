# Ordered residue repeats give two new short-slab cuts

**PROVED, necessary for the synchronized branch.** In the model of the [sharp unordered mod-15 veto](https://github.com/eliottcassidy2000/each-problem/blob/0b26dc80c4012959244aa69635ae96fd5c76623f/gilbreath/three-loss-sharp-mod15-two-class-veto.md), let R_p count **gaps whose endpoints agree modulo p**, for p=3,5. This is an ordered read: it is not a histogram of individual primes. For every finite path, with N gaps and quotient sum Q,
```
3R_3 + 6R_5 ≤ 2Q − N + 1,
15R_5       ≤ 4Q − 2N + 14.
```
For N=345744867380 and Q≤259308653508 this gives R_3≤57624146545 and R_5≤23049658619, plus the stronger simultaneous check 3R_3+6R_5≤172872439637. Any block exceeding one of these bounds excludes that synchronized short-slab branch. This does not assert these lower bounds on repeat counts for actual primes.

## Finite proof with endpoints

In the chart u=p/4 mod 15 the move is u'≡u+8−t. Let c(u,u')=[u+8−u']_15, its minimum legal nonnegative quotient. The two reduced costs
```
w_1 = 2c−1−3·1_{u≡u' mod 3}−6·1_{u≡u' mod 5},
w_2 = 4c−2−15·1_{u≡u' mod 5}
```
dominate F_i(u')−F_i(u) for the following respective potentials on (1,2,4,7,8,11,13,14):
```
F_1 = ( −1,0,−1,−1, 0, 0, −1, 0)
F_2 = (−11,0,−8,−5,−9,−6,−14,−3).
```
These are shortest-path potentials with a free start, with range 1 and 14. The 64 direct verifications below suffice for the inequalities by telescoping; larger legal quotients only improve them. The ranges cannot be reduced in estimates valid for every path: edges 2→7 have weight −1 for the first cost, and the path 2→7→14→4→11→1→8→13 has weight −14 for the second.

## Optimal polygon for these two repeat counts in the wheel model

At Q/N≤3/4 the closed-walk region in coordinates (R_3/N,R_5/N) is the convex quadrilateral
```
(0,0), (1/6,0), (1/30,1/15), (0,1/15).
```
The two potentials bound it from outside, now without endpoint terms. Attain (0,0) by the bounce (1,8). The other vertices are attained by joining, at 1, respectively: 23 bounces and two copies of A; 25 bounces and two copies of B; 26 bounces and one copy of C, where
```
A = (1,7,13,4,11,2,8),     (cost, R_3, R_5)=(11,5,0)
B = (1,7,14,4,11),         (cost, R_3, R_5)=(10,1,2)
C = (1,8,13,2,7,14,4,11),  (cost, R_3, R_5)=(19,0,4).
```
All three concatenations have length 60 and cost 45. Since they share the same start, every rational point in the polygon is attained by some closed walk, and these walks approximate all other points. This is wheel-model sharpness, not prime realization.

## Which mark remains missing

The cyclic orders (1,8,4,11) and (1,4,8,11) have identical one-point residue counts modulo 15 (thus on all its divisors), and both have zero visits to u=2 or 13. Their R_3 are respectively zero and two. This is the same information issue as [unpaired port histograms](https://github.com/eliottcassidy2000/abstract-structures/blob/997450a6995b05736dd45304f9a1719b22a5ef5c/marked-matching-walk/unpaired-port-histograms-first-hidden-collision-by-girth.md): keeping the labels and losing their adjacency loses the repeat read. Conversely the ordered cut does not obsolete the unordered mod-15 mark. The 1/2 and 1/4 independent reference repeat rates are not guaranteed in any actual short slab. [Lemke Oliver–Soundararajan](https://arxiv.org/abs/1603.03720) give a conjectural framework for corrections to consecutive-prime residue frequencies; a prefix prediction is not the uniform short-interval lower bound needed here.

```js
const u=[1,2,4,7,8,11,13,14], i=x=>u.indexOf(x);
const c=(x,y)=>(x+8-y+15)%15, r=(p,x,y)=>+(x%p===y%p);
const w=[(x,y)=>2*c(x,y)-1-3*r(3,x,y)-6*r(5,x,y),
         (x,y)=>4*c(x,y)-2-15*r(5,x,y)];
const f=[[-1,0,-1,-1,0,0,-1,0],[-11,0,-8,-5,-9,-6,-14,-3]];
for(let j=0;j<2;j++)for(const x of u)for(const y of u)
 if(w[j](x,y)<f[j][i(y)]-f[j][i(x)])throw Error('potential');
const p=[2,7,14,4,11,1,8,13];
if(w[0](2,7)!==-1 || p.slice(1).reduce((s,y,j)=>s+w[1](p[j],y),0)!==-14)
  throw Error('endpoint witness');
const cs=[[1,8],[1,7,13,4,11,2,8],[1,7,14,4,11],[1,8,13,2,7,14,4,11]];
const expect=['1,0,0','11,5,0','10,1,2','19,0,4'];
cs.forEach((p,j)=>{
 const a=[0,0,0];p.forEach((x,k)=>{const y=p[(k+1)%p.length];
  a[0]+=c(x,y);a[1]+=r(3,x,y);a[2]+=r(5,x,y);});
 if(a.join()!==expect[j])throw Error('cycle');
});
```
