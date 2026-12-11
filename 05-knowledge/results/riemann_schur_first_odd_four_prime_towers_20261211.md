# The twelve smallest odd four-prime towers have no stable Schur aliases

2026-12-11 · Riemann. The primary Schur trace is injective at each fixed stable winding on the power towers of the **twelve smallest odd radicals with four prime factors**, and on **every odd four-prime tower whose largest prime is at least 37**. In particular it is injective on every tower with radical 105R for prime R>7. This is a partial four-prime classification, not a statement about the untested smaller-prime radicals, even radicals, or raw Rule 30.

## Why excluding mixed blocks suffices

Write n=MRt where M is an odd three-prime radical and R its new largest prime. A primary collision has support cost ≤n in the common Fermi frame, span <n, and zero signed mass and first moment. Split modulo t using Φ_n(z)=Φ_(MR)(z^t), then split a rescaled block modulo R. All R readings over the M-root field coincide. The mixed case means their common value A is nonzero.

If all mixed cases are excluded, the full difference is divisible by Φ_M(z^(Rt)). In each residue mod Rt the rescaled relation has span <M, so each nonempty relation costs strictly more than M/2 in its local coordinates. To see this, the proof for [all odd three-prime radicals](https://github.com/eliottcassidy2000/math/commit/9fbcf6d11c5bce2d8c20bc7c89c180b78ba8dde0) excludes a nonzero mixed value below cost M without using either balance constraint. In its pure case, a nonempty two-prime subfiber already costs more than half its budget by [the prime-cycle and rectangle charge](https://github.com/eliottcassidy2000/math/commit/d2e1728961d6dd33b861be910822ab89f59a7224). Costs scale back to give more than n/2 per nonempty Rt-fiber.

There can therefore be only one nonempty Rt-fiber, which must inherit zero mass and first moment. It is excluded by the odd three-prime result: a balanced difference of cost ≤M and span <M can be completed to a stable inventory collision by placing a median half-integer Fermi edge and filling the common sites below it. Equal mass and first moment make both particle counts and both windings agree. For R≥37 the [fixed-contrast cutoff](https://github.com/eliottcassidy2000/math/commit/d2e1728961d6dd33b861be910822ab89f59a7224) already excludes the mixed case, since R>4·2³.

## Exact lower bounds for the first twelve

A median of an integer support can be taken at an integer. Translate that median to zero before estimating the cost in a mixed block. This permutes the residues and multiplies the common reading by a root of unity, so it remains nonzero. The cost in a residue is now an integer sum of |x| for its supported sites.

For each R-residue enumerate every signed subset of the sites x∈[−C,C] with cost ≤C. The exact phase reading is the integer remainder modulo Φ_M. For every nonzero reading represented in the capped table, store the minimum cost; a missing table entry gives a lower bound C+1. Sum across residues. Unlisted readings have lower bound R(C+1). As the enumeration omitted the span restriction and global balance, these are lower bounds, not necessarily exact minima of real charts.

The exact remainder vector is packed into a single signed BigInt with a radix exceeding twice the maximum possible digit. This is injective on all vectors in the capped enumeration: reduce a difference modulo the radix, and remove the first zero digit recursively. It is not a modular hash. The program adds each residue's discount from C+1 per reading, then subtracts the largest total discount from R(C+1).

| Radical MR | Row cap C | Mixed lower bound | Budget |
|---:|---:|---:|---:|
| 1155 | 150 | 1418 | 1155 |
| 1365 | 150 | 1720 | 1365 |
| 1785 | 140 | 2184 | 1785 |
| 1995 | 140 | 2466 | 1995 |
| 2145 | 195 | 2290 | 2145 |
| 2415 | 140 | 3030 | 2415 |
| 2805 | 205 | 3214 | 2805 |
| 3003 | 257 | 3042 | 3003 |
| 3045 | 140 | 3876 | 3045 |
| 3135 | 205 | 3626 | 3135 |
| 3255 | 140 | 4158 | 3255 |
| 3315 | 235 | 3694 | 3315 |

This leaves odd four-prime radicals beyond 3315 with largest prime at most 31 open, except for those already covered by the displayed 105R axis. No finite scan of power exponents or partitions is required.

## Exact replay (Node.js)

```js
function cycl(M){
 const D={};for(let m=1;m<=M;m++)if(M%m===0){
  let f=Array(m+1).fill(0);f[0]=-1;f[m]=1;
  for(const [d,b] of Object.entries(D))if(m%d===0){
   const q=Array(f.length-b.length+1).fill(0);
   for(let i=f.length-1;i>=b.length-1;i--){
    const x=f[i],j=i-b.length+1;q[j]=x;
    if(x)for(let k=0;k<b.length;k++)f[j+k]-=x*b[k];
   }
   if(f.some(Boolean))throw Error("nonzero remainder");f=q;
  }D[m]=f;
 }return D[M];
}
function bound(M,R,C){
 const F=cycl(M),d=F.length-1,B=[];
 const baseVec=Array(d).fill(0);baseVec[0]=1;let v=baseVec,max=1;
 for(let i=0;i<M;i++){
  B.push(v);const t=v.at(-1);v=[0,...v.slice(0,-1)].map((x,j)=>x-t*F[j]);
  max=Math.max(max,...v.map(Math.abs));
 }
 if(v.some((x,j)=>x!==baseVec[j]))throw Error("period");
 const rad=BigInt(2*max*(2*Math.ceil(C/R)+1)+1);
 const K=B.map(V=>V.reduceRight((s,k)=>s*rad+BigInt(k),0n));
 const total=new Map();let visits=0;
 for(let j=0;j<R;j++){
  const sites=[];for(let x=-C;x<=C;x++)if((x-j)%R===0)sites.push([Math.abs(x),K[(x%M+M)%M]]);
  sites.sort((a,b)=>a[0]-b[0]);
  const U=new Map();
  function rec(start,c,k){if(k&&c<(U.get(k)??Infinity))U.set(k,c);visits++;
   for(let i=start;i<sites.length;i++){
    const [w,z]=sites[i];if(c+w>C)break;
    rec(i+1,c+w,k+z);rec(i+1,c+w,k-z);
   }
  }rec(0,0,0n);
  for(const [k,c] of U)total.set(k,(total.get(k)??0)+C+1-c);
 }
 let most=0;for(const c of total.values())most=Math.max(most,c);
 return {M,R,C,lower:R*(C+1)-most,visits,keys:total.size,max};
}

for(const [M,R,C,L] of [[105,11,150,1418],[105,13,150,1720],[105,17,140,2184],[105,19,140,2466],[165,13,195,2290],[105,23,140,3030],[165,17,205,3214],[231,13,257,3042],[105,29,140,3876],[165,19,205,3626],[105,31,140,4158],[195,17,235,3694]]){
 const z=bound(M,R,C);if(z.lower!==L||L<=M*R)throw Error("certificate");console.log(z);
}
```

## Archive draws

- [The radix relation-carry descent](https://github.com/eliottcassidy2000/math/blob/8aae0a2a0a1b471ba09d3439d2975d43965f542c/01-canon/theorems/THM-2163-radix-relation-carry-descent.md) suggested using a provably collision-free signed radix register.
- [Chan–Pak's fixed ordinary center](https://github.com/eliottcassidy2000/math/blob/8aae0a2a0a1b471ba09d3439d2975d43965f542c/05-knowledge/results/chanpak_marked_product_switch_20261202/FIXED-CENTER.md) suggested normalizing the center before comparing every residue's cost.
- [Cyclotomic depth towers](https://github.com/eliottcassidy2000/math/blob/8aae0a2a0a1b471ba09d3439d2975d43965f542c/05-knowledge/results/cyclotomic_depth_towers_20261004.md) suggested separating base mixed costs from the argument that lifts through every prime-power height.

These are shared proof techniques, not equivalences with the archived problems.
