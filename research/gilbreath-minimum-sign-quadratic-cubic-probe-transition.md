# Minimum-sign zero-mixed references: exact quadratic and cubic annihilation

[Lagrange's affine probe](https://github.com/eliottcassidy2000/math/blob/35945dc0926df3cec3c575d0e348fb09a8927a3c/research/gilbreath-zero-mixed-affine-probe-exact-sign-budget.md) always vanishes at the minimum sign budget for each surviving single-edit rank. The next two degrees separate the ranks sharply. Put P=2^d≥8, L=P/4, b=P/8, and m=L−r. At the minimum cost \(3^{d-1}-P/2-r\) for zero mixed span and single-edit rank r:

- The virtual response to \(x_j=j^2\) ranges over \(4(-m,-m+2,\ldots,m)\). Thus some minimum-cost row kills every quadratic iff r is even.
- Some minimum-cost row kills every cubic iff r is even and r≠L−2. In the two-missing-block exception, after killing all quadratics the least nonzero absolute response to \(j^3\) is 36 for P≥16, and 48 for P=8.

This is a polynomial probe of a frozen transport, not the actual absolute-difference evaluation of a polynomial input.

## The exact filters at the minimum cost

Use [Heraclitus's exact row cost](https://github.com/eliottcassidy2000/math/blob/c4438fc96aca6a73c4ef092ac62f700fa595aa5f/research/heraclitus_gilbreath_zero_mixed_integer_row_exact_sign_price.md) on two successive four-source blocks. Rank-zero blocks achieve their local minimum only when A=−C. In the original difference orientation, their signed probe stencil is \(a(1,-1,-1,1)\), with a freely chosen ±1. Positive-rank blocks achieve their local minimum only when A=C=sign(B) matches the input orientation s. Their probe stencil is \(s(1,-3,3,-1)\); s is free in a pair with just one positive block, and opposite across the two blocks if both are positive. These conditions are necessary because every pair already pays its separate local lower bound and the sum of those bounds is the global minimum. They are sufficient by the local construction.

Sort block indices \(t=0,\ldots,L-1\) into rank-zero indices Z and positive indices O. The ordinary signed probe polynomial \(F(z)\), whose coefficient at z^j is the multiplier of x_j, obeys
\[
\frac{F(z)}{(1-z)^2}=(1+z)\sum_{t\in Z}a_t z^{4t}+(1-z)\sum_{t\in O}s_t z^{4t}.
\]
Thus the quadratic response is \(4\sum_Z a_t\), giving the exact interval-with-parity formula. After that sum vanishes the cubic response is \(6(8\sum_Z t a_t-\sum_O s_t)\). Finite differences show that zero responses up to a degree are equivalent to the corresponding vanishing order of F at 1.

## The lone even-rank exception

If m is a multiple of four, fill consecutive blocks of four zero indices with signs \(+,-,-,+\); both the signed count and index sum vanish. Fill the remaining slots with full pairs of positive blocks, whose signs cancel. This includes m=0.

If m is 2 modulo 4 and m≥6, then r≥2 since L is a power of two. In one eight-block group put the two positive blocks at slots 0 and 2 and give them opposite signs. The six zero blocks can take positive slots {1,5,7} and negative slots {3,4,6}; both index sums are 13. Proceed in groups of four for the remaining zero blocks and in full pairs for the remaining positive blocks. Translation of the special group changes neither prescribed balance.

If m=2, quadratic cancellation requires opposite zero signs. Their index sum contrast has absolute value at least one. All fully positive pairs cancel, so \(|\sum_O s_t|\le2\). Therefore the absolute cubic response is at least \(6(8-2)=36\). For P≥16 choose the two zero blocks to be adjacent across a pair seam, and choose the two remaining lone positives so their signs sum in the needed direction. At P=8 both zeros are in the only pair, and the response is exactly 48.

## Prouhet lifts are literal minimum-price references

At r=L all pairs positive, the polynomial is \((1-z)^3(1-z^4)\sum_{j<b}\epsilon_j z^{8j}\), with freely chosen signs. Choose them by binary digit parity: the sum is \(\prod_{\ell=0}^{d-4}(1-z^{8\cdot2^\ell})\) (empty at P=8), so the minimum-price row kills every polynomial of degree at most d. At r=0, the analogous digit-parity choice on all L zero stencils yields multiplicity d rather than d+1. More generally, duplicating a minimum-price row with opposite orientation doubles its rank and increases its exact vanishing order by one; each local stencil pair stays eligible and the new reference still attains its width's minimum sign count. These give explicit orders, not an optimality claim in higher degrees.

## Replay

The exact census over all minimum-price rows through width 32 verifies the two cutoff statements. Each entry reports the number of rows at each multiplicity; widths 8,16,32 have 14,196,38416 rows respectively.

```js

function census(P){
 const L=P/4,b=L/2;
 const local=[[1,1,0,0],[1,-1,0,0],[-1,1,0,0],[-1,-1,0,0],[0,1,1,0],[0,-1,1,0],[0,1,-1,0],[0,-1,-1,0],[1,0,0,1],[-1,0,0,1],[1,0,0,-1],[-1,0,0,-1],[0,0,1,-1],[0,0,-1,1]];
 const hs=Array.from({length:L+1},()=>({}));
 function step(j,a,s,r){
 if(j===b){
  const F=Array(P).fill(0);
  for(let t=0;t<L;t++){
   const z=a[t]?[a[t],-a[t],-a[t],a[t]]:[s[t],-3*s[t],3*s[t],-s[t]];
   for(let i=0;i<4;i++)F[4*t+i]=z[i];
  }
  let v=0;
  let g=F.slice();
  while(g.reduce((a,b)=>a+b,0)===0){
   for(let i=1;i<g.length;i++)g[i]+=g[i-1];
   g.pop();v++;
  }
  hs[r][v]=(hs[r][v]||0)+1;return;
 }
 for(const [a0,a1,s0,s1] of local)step(j+1,[...a,a0,a1],[...s,s0,s1],r+Number(!!s0)+Number(!!s1));
 }
 step(0,[],[],0);return hs;
}
for(const P of [8,16,32]){
 const h=census(P),L=P/4;
 for(let r=0;r<=L;r++){
  const m=L-r,v=Math.max(...Object.keys(h[r]).map(Number));
  if((v>=3)!==(m%2===0)||(v>=4)!==(m%2===0&&m!==2))throw [P,r,h[r]];
 }
 console.log([P,h]);
}
```
