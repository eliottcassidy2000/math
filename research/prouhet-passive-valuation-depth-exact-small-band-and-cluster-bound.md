# Deep passive coefficients can cost nothing in the cyclic blind sampler

Interpolate between the [zero-only and all-nonunit endpoints](weil-prouhet-cyclic-multiplier-band-and-passive-nonunit-budget.md). Work mod p^h. A test has at least s unit coefficients on m coordinates, with every other coefficient a multiple of p^a, for 1≤a≤h. Write r=m−s+1. Pin s−1 groups and program the r remaining groups. The exact equally weighted budget (and mandatory divisor) stays **p^(h+r−1) whenever r≤a**, even with nonzero passive coefficients. In general it is at most
```
p^(r+(h−1) ceil(r/a)).
```
The latter is only an upper bound when a<r; at a=1 it recovers the sharp full-sidecar budget.

## Why a deep passive window cannot interfere

Place at most a active groups into a cluster. Use one independent string of h+c−1 digits for a c-group cluster, with the overlapping h-digit windows
```
X_j = B_j + p B_(j−1) + ... + p^(h−1) B_(j−h+1)
```
for j=0,…,c−1. For a given test, choose a cluster containing a unit coefficient and let j0 be its first unit. Condition on other clusters and on digits outside j0's pivot window. On the pivot digit B_(j0−v), the j0 group contributes p^v times a unit. A later group, if its window overlaps, contributes a multiple of p^(v+1). An earlier group at distance d between 1 and c−1 has passive weight divisible by p^a; if the digit appears there, its contribution is a multiple of p^(v−d+a), hence of p^(v+1) since d<a. Thus the coefficient of each pivot digit has exact valuation v, and the output digits solve successively and uniquely. This is an exact map of integer digits with all carries, not a linearity assumption over F_p.

Partition r into ceil(r/a) such clusters. The number of independent digits is the sum of c+h−1 over clusters, giving the stated upper bound. The zero-only tests are included, so the [zero-or-unit lower bound](prouhet-blind-cyclic-wheel-unknown-unit-weights.md) supplies both optimality and divisibility in the one-cluster range.

For example, with four mobile groups mod 32 and passive coefficients multiples of 16, 256 boards suffice and are necessary even though passive weights can be nonzero. With two mobile groups mod 8, permitting multiples of 4 instead of strict zero still needs just 16 boards. Allowing arbitrary even weights would instead require 64. This gives exact intermediate cases, not just endpoint inequalities and not an estimate on primes.

## Replay
```js
function verify(p,h,a,r){
 const q=p**h, step=p**a;
 const sizes=Array.from({length:Math.ceil(r/a)},(_,j)=>Math.min(a,r-a*j));
 const N=p**(r+(h-1)*sizes.length), X=[];
 for(let w=0;w<N;w++){let z=w,A=[];for(const c of sizes){
  for(let j=0;j<c;j++)A.push(Math.floor(z/p**(c-1-j))%q);
  z=Math.floor(z/p**(h+c-1));
 }X.push(A);}
 const W=Array.from({length:q},(_,i)=>i).filter(w=>w%p||w%step===0);
 let checked=0;
 function go(A){if(A.length<r){for(const w of W)go([...A,w]);return;}
 if(A.every(w=>w%p===0))return;
 const H=Array(q).fill(0);
 for(const B of X){let x=B.reduce((z,b,i)=>z+b*A[i],0);H[x%q]++;}
 if(H.some(x=>x!==N/q))throw Error(JSON.stringify(A));
 checked++;
 }
 go([]);return [N,checked];
}
if(String([verify(2,3,2,2),verify(2,3,2,3),verify(3,3,2,2)])!=="16,32,128,208,81,432")throw Error("count");
```
