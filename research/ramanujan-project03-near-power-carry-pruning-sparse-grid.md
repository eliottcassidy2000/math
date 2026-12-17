# Exact sparse carry grid for Project 03 gaps just above a prime power

The [higher-digit carry-pruned inverse](https://github.com/eliottcassidy2000/absolute-shtuka/blob/75fcc14a51619681a90839d148172fa23bf58551/research/project03-wild-jet-higher-digit-carry-pruning.md) retains a grade at displacement k from the input iff v_p binom(g,k)<h, where g is the full gap and h=ceil(M/ρ) for target M uniformizer digits. For g=p^t+u it is possible to list those grades **without scanning 0 through g**, and evaluate the retained normalized blocks without products of length g.

## Exact retained sets

Take 0≤u<p^L with 0≤L≤t and put q=p^L, T=t−L, Q=p^T. Write k=qz+b, 0≤b<q. Let c_b be the number of borrows in the L low digits of u−b, counting the outgoing borrow if present.

* If b≤u, no borrow crosses the seam. The high subtraction is Q−z, so the valuation is c_b+v_p binom(Q,z). For 0<z<Q the last term is T−v_p(z); it is zero at z=0,Q.
* If b>u, the incoming borrow crosses all T high zero digits of p^T, regardless of the digits of z. The valuation is c_b+T for every 0≤z<Q. There is no index with z=Q and b>u.

Consequently for b≤u with h>c_b the retained z are the multiples of p^max(0,T−h+c_b+1) from 0 through Q, giving p^min(T,h−c_b−1)+1 values. For b>u retain all Q values iff h>c_b+T. These formulas include both endpoints. If h≤T it suffices to enumerate b=0,…,u; there are at most (u+1)(p^(h−1)+1) retained grades. On the complete-digit family u=p^L−1 from the [full reverse discount](https://github.com/eliottcassidy2000/math/blob/1e275a0785b31611a56ba56bc357fe0a1a0e17af/research/ramanujan-project03-wild-jet-full-logarithmic-discount.md), all c_b=0, so the count is exact: p^L(p^min(T,h−1)+1). For p=3, t=30, u=8 and h=3, only 90 grades are needed out of more than 200 trillion.

## A scalable modular implementation

For fixed p, fixed precision M and bounded branch number, and u polynomial in log g, this makes the normalized block oracle polynomial in log g, once t is large enough that h≤T. Here are the remaining two fast evaluations (rather than building the full Pascal triangle in the reference replay).

1. To compute ordinary binomials modulo p^h, tabulate the products of p-units over residues modulo p^h. The unit part U(n) of n! is the product of the unit prefix up to n and U(floor(n/p)). Each unit prefix is full periods followed by one prefix of the table. Recurse O(log_p n) times, combine the three unit parts and the known factorial valuations, and reduce into the DVR. This uses only modular unit inverses. Valuations for individual transitions use the same factorial digit sums.
2. The normalized entry product in the source is ∏_(0≤v<g')(a−v p^δ/λ), times an offset unit. Modulo the uniformizer power M each factor repeats with period p^max(0,h−δ), because λ is a unit and ρ is the valuation of p. Compute one period, raise it to the full-period count, then multiply the remainder. This works for nonunits as well, with no division of that product.

Now execute the cited precision recursion only on the enumerated grid, restricting each result to the required precision. Both routines work in logarithmically many modular operations in the gap with fixed p and precision; enumerating the sparse grid and processing all pairs is polynomial in log g under the stated bounds. This concerns **one target block** at fixed precision. It does not give a polylog algorithm for arbitrary shapes, arbitrary simultaneous gap budgets, or high precision growing with t.

Archive connection: the [half-time Kummer card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-half-time-carry-kummer-tap-budget.md) uses the same grid for a pure power of two in a very different readout. The additions here are the exact short low suffix, the no-borrow/borrow split, and the modular evaluation of entire local jet blocks.

## Replay

Compare the two-piece formula against factorial valuations for 97,482 indices in 289 near-power cases over p=2,3,5,7.

```js
const vp=(n,p)=>{let e=0;while(n&&n%p===0){n/=p;e++}return e}
function split(n,k,p,L,t){
 const q=p**L,z=Math.floor(k/q),b=k%q,u=n-p**t,T=t-L,Q=p**T;
 let c=0,carry=0,x=u,y=b;
 for(let j=0;j<L;j++){carry=Number(y%p+carry>x%p);c+=carry;x=Math.floor(x/p);y=Math.floor(y/p)}
 if(carry)return c+T;
 return c+(z===0||z===Q?0:T-vp(z,p));
}
let cases=0,entries=0;
for(const p of [2,3,5,7])for(let t=1;p**t<=1200;t++)for(let L=0;L<=t;L++){
 const q=p**L;
 for(const u of [...new Set([0,Math.floor(q/3),q-1])]){
  let n=p**t+u,F=new Array(n+1).fill(0);
  for(let i=1;i<=n;i++)F[i]=F[i-1]+vp(i,p);
  for(let k=0;k<=n;k++){if(split(n,k,p,L,t)!==F[n]-F[k]-F[n-k])throw Error('carry');entries++}
  cases++;
 }
}
console.log({cases,entries});
```
