# Shared guards save slots but cost powers of the logarithm

2026-12-12. [The fully shared rail product](https://github.com/eliottcassidy2000/math/commit/7de47afd263056f3675ecf10131e6e26e3eb4d27) fixes the arithmetic cost of one long chain. There is also a sharp packing cost for **many short shared chains**. It is not captured by looking at one chain's minimum common gap.

For fixed r>=1, a chain of r independent one-point switches shares one guard gap between each consecutive pair. Its half-gaps are m, then (m−a_0,m+a_0) or its reverse, then m, then the next pair, and so forth, ending in m, with 0<a_j<m. Its selected sites number 3r+2; its union over all bit choices has 4r+2 sites. Let R tend to infinity and allow the common guard and all amplitudes to vary independently from chain to chain. Then the least span of R physically disjoint chains with admissible union is

    Theta_r(R (log R)^(r+1)).

The lower bound already follows if just **one overall assignment** is admissible, because it reads only the two fixed rails. The theorem is for fixed r and does not assert uniform constants as r grows, or existence of actual primes realizing the sites.

More generally, let N be the total span of a packing containing k switches grouped into maximal shared-guard runs, and let K_r count the switches lying in runs of length at least r. For every fixed r,

    K_r <= C_r N / (log N)^(r+1).

The lower bound applies if one assignment is admissible. Thus if N=O(k log²k), at most O(k/log k) switches can be in runs of length at least two. Near-optimal span forces almost all switches to be isolated, even though a long chain saves nearly two selected sites per switch.

## Exact rank of one chain's marked geometry

In half coordinates a chain beginning at x has fixed rails

    x+3jm, x+(3j+1)m,          0<=j<=r,

and its mobile alternatives are

    x+(3j+2)m±a_j,            0<=j<r.

Use the doubled ordinary coordinates for prime-tuple admissibility. Doubling changes no coefficient rank. In the [affine motif packing theorem](riemann_admissible_affine_motif_packing_rank_density_law_20261212.md), the 2r+2 rail forms have rank two on (x,m), so their density is r+1. No other subset is denser:

- Let g be the number of selected rail forms, and q the number of amplitude indices for which at least one mobile alternative is selected. There are at most g+2q selected forms.
- If g>=2, the rank is at least q+2: projecting mobile forms onto the amplitude axes gives rank q and the distinct rail forms span two independent directions in the kernel of that projection. Consequently the density is at most (2r+2+2q)/(q+2)<=r+1.
- If g=1, the rank is at least q+1, giving density at most (1+2q)/(q+1)<2. If g=0, the rank is at least q, giving density at most 2.

Hence the exponent is exactly r+1. The cone 0<a_j<m is open and full-dimensional. Small-prime local admissibility for the upper bound is obtained by making all parameters multiples of a fixed product of the relevant small primes. One may include Q_r from the exact rail constraint in that product without affecting the exponent, since r is fixed. The lower sieve uses the rails alone, which are present in every assignment. This proves the homogeneous packing law.

## Counting longer runs without assuming a common hole across assignments

From each run of length L>=r, extract floor((L+1)/(r+1)) subchains of length r separated by at least one unused switch. Their marked span intervals are disjoint, even allowing neighboring maximal runs to touch at an endpoint (discarding alternate extracted subchains if needed at those boundaries changes only a constant). Each contributes two rails of the r-chain form. Since floor((L+1)/(r+1))>=L/(2(r+1)), this extracts a constant times K_r disjoint subchains.

Work in any one admissible assignment. Its selected points contain all extracted rails, so the rail union is admissible even if no common missing residue works for all other assignments. Apply the lower-bound part of the rank law to these disjoint rank-two rail motifs in the original span N: that proof gives count O_r(N/(log N)^(r+1)) directly (the logarithm there is of the physical span). This gives the inequality for K_r and the isolation conclusion.

The two effects should be separated. When r grows, the arithmetic cost internal to one chain includes the prime product Q_r. At fixed r, copies of this same chain shape still have a global packing exponent r+1. The latter comes from the rank-two fixed rails, not from the number of switch amplitudes one can tune.

Archive connections:
- [Shared-owner guards in modular tiling atoms](https://github.com/eliottcassidy2000/math/commit/6f81e3155f70f5c6c124564045e0a245739282) suggested treating a shared guard as a common marked restriction, not as a free slot saving.
- [Typed Chan–Pak guard-square obstructions](https://github.com/eliottcassidy2000/math/commit/06c7209ba6559d931755a83c04cceafed69d23e3) motivated counting variation directions separately from the low-rank frame that fixes the guards.
- [Audit of uniform Collatz run-shift families](https://github.com/eliottcassidy2000/math/commit/213896c26ff649d41cba2906bea416637f445454) suggested keeping the uniform fixed-run theorem separate from regimes in which run length grows.

The replay checks every marked-rank subset for the first three chain lengths.
```js
function sharedRanks(){
 const rank=A=>{A=A.map(row=>row.map(BigInt));let r=0;for(let j=0;j<A[0].length&&r<A.length;++j){
  const k=A.findIndex((x,i)=>i>=r&&x[j]);if(k<0)continue;[A[k],A[r]]=[A[r],A[k]];
  for(let i=r+1;i<A.length;++i){const c=A[i][j],p=A[r][j];if(c)A[i]=A[i].map((z,h)=>p*z-c*A[r][h]);}
  ++r;
 }return r;};
 const out=[];
 for(let r=1;r<=3;++r){
  const V=[];for(let j=0;j<=r;++j)for(const b of [0,1])V.push([1,3*j+b,...Array(r).fill(0)]);
  for(let j=0;j<r;++j)for(const b of [-1,1])V.push([1,3*j+2,...Array.from({length:r},(_,i)=>i===j?b:0)]);
  let best=0;for(let mask=1;mask<1<<V.length;++mask){const A=V.filter((_,i)=>mask>>i&1);best=Math.max(best,A.length/rank(A));}
  if(best!==r+1)throw Error("density");out.push([r,V.length,best]);
 }
 return out;
}
console.log(sharedRanks()); // [[1,6,2],[2,10,3],[3,14,4]]
```
