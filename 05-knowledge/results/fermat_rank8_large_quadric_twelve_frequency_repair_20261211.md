# Exactly twelve frequencies repair the 136-point rank-eight quadric

December 11, 2026. The [eleven-frequency lower bound](https://github.com/eliottcassidy2000/math/commit/0202e18e4148abbe48ecfb81249aefe71ab111ec) is sharp. The rank-eight supports now have exact repair costs: **10** for 120 odd frequencies ([symplectic simplex](https://github.com/eliottcassidy2000/math/commit/2bf7c0e2218fa70271801fddb9e9560fa207dbf5)), and **12** for 136 odd frequencies. Counts here include every exterior frequency that carries a nonzero coefficient. The lift below does not require a convention about a specially free frequency.

Write x as four ordered binary pairs, and put Q(x)=x₁x₂+x₃x₄+x₅x₆+x₇x₈ modulo 2. The odd word is h=1−Q. This word has 136 ones. Affine coordinate changes carry the witness to any nondegenerate quadratic with 136 ones and preserve all the required Walsh divisibilities.

For each pair write 0,1,2 according to its Hamming weight. Sort the first three pair weights into a single triple; keep the last weight separate. The integer lift w is the following table:

| First three pair weights | Last 0 | Last 1 | Last 2 |
|--|--:|--:|--:|
| 000 | 41 | 1 | 0 |
| 001 | 27 | 7 | 0 |
| 002 | 0 | 0 | 11 |
| 011 | 1 | 1 | 0 |
| 012 | 0 | 0 | 1 |
| 022 | 7 | 7 | 6 |
| 111 | 3 | 3 | 0 |
| 112 | 0 | 0 | 3 |
| 122 | 5 | 1 | 2 |
| 222 | 14 | 6 | 1 |

All entries have parity h. Outside its odd support only four types are nonzero: (222,0), (222,1), (022,2), (122,2). They have respectively 1,2,3,6 physical frequency points, giving twelve total. The corresponding even coefficients are 14,6,6,2. Every unnormalized Walsh sum is a multiple of 64, as the direct 256-character replay verifies.

The construction uses the permutation symmetry of the first three pairs together with swaps within each pair, not the full symmetry between all four pairs. It was found by solving the following elementary congruences over the orbit variables: for any coordinate subset I of size <6, the Boolean moment Σ_x w(x)∏_(i∈I)x_i must be divisible by 2^(6−|I|). Necessity follows by expanding each x_i as (1−(−1)^(x_i))/2, and sufficiency follows by expanding each character as ∏_(i∈I)(1−2x_i). The table itself needs no solver.

The lower bound from Lagrange excludes eleven on the 136-point side, so this certificate proves the optimum rather than merely giving an upper bound. Tensoring with the constant-one vector on a radical of dimension s gives exactly 12·2^s on every rank-eight word of this side that is constant on its radical: restriction to the parallel eight-flats supplies the matching lower bound. This does not settle the nondegenerate rank-ten bounds.

## Replay

```js
const table={
 "000":[41,1,0], "001":[27,7,0], "002":[0,0,11], "011":[1,1,0],
 "012":[0,0,1], "022":[7,7,6], "111":[3,3,0], "112":[0,0,3],
 "122":[5,1,2], "222":[14,6,1]
};
const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
const V=Array.from({length:256},(_,x)=>x);
const pw=x=>[0,1,2,3].map(i=>pop((x>>(2*i))&3));
const Q=x=>pw(x).filter(a=>a===2).length%2;
const h=x=>1-Q(x);
const w=x=>{const a=pw(x);return table[a.slice(0,3).sort().join("")][a[3]];};
const S=V.filter(x=>!h(x)&&w(x));
if(S.length!==12||V.filter(h).length!==136||V.some(x=>w(x)%2!==h(x)))throw Error("support");
const W=V.map(y=>V.reduce((s,x)=>s+(pop(x&y)%2?-w(x):w(x)),0));
if(W.some(x=>x%64))throw Error("divisibility");
console.log({corrections:S.length, uniqueWalsh:[...new Set(W)].sort((a,b)=>a-b)});
```
