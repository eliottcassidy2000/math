# Pair-span Fourier certificate: every cut misses at least seven pure triangles

On the connected 81-vertex degree-16 ternary board, **every vertex cut leaves at least seven of the 216 pure triangles monochromatic**. A literal cut leaves 12, so the pure-line obstruction is now between 7 and 12, equivalently the graph's maximum cut is between 408 and 418 edges. This does not change the 221–225 interval for unrestricted triangle-free selectors.

This extends [Weil's line projection gate](https://github.com/eliottcassidy2000/math/blob/7ea06784671837bd87f8cc65516305916ef7bafe/research/erdos151-ternary-direction-hyperplane-cut-gate.md) and his [five-miss refinement](https://github.com/eliottcassidy2000/math/blob/3486e7dacf365c6a31df47e1021679531d9cd804/research/erdos151-ternary-cut-spectral-rigidity-and-odd-transversal.md). The added observation is that the projections onto **two-direction spans** are constrained by oddness too. A weighted incidence certificate makes the first equality case rigid.

## Fourier bound

Let f in {−1,+1} encode the cut, let M count monochromatic pure lines, and let μ be the mean of f. With Fourier coefficients normalized by 1/81, let k(h) count selected directions killed by h. Line projection as in Weil's proof gives

    D := Σ_h (k(h)−1)|fhat(h)|² = 8M/243 − 1/9.

Every nonzero h kills at least one direction, and k(0)=8, so D≥7μ².

For a two-dimensional span W of two selected directions, the averaging operator P_W projects onto h annihilating W. Every W-coset has 9 vertices, hence its signed sum is odd. Therefore ||P_W f||²≥1/81. The 20 pair spans, where repeated representations are identified, split into five orbits under the signed linear stabilizer. Their weights are:

| Representative selected pair (ternary integers) | Orbit size | Weight per span |
| --- | ---: | ---: |
| 1,3 | 4 | 1/2 |
| 1,27 | 2 | 1 |
| 1,30 | 8 | 3/4 |
| 4,9 | 4 | 1/2 |
| 4,37 | 2 | 1 |

The total weight is 14. For every nonzero h, the total weight of spans it annihilates is at most k(h)−1. This is a finite incidence check over the 40 projective h; the replay verifies it by integer arithmetic after multiplying weights by four. At h=0 that weight is 14, seven larger than k(0)−1. Thus

    D ≥ Σ_W weight(W) ||P_W f||² − 7μ² ≥ 14/81 − 7μ².

Together the two bounds give D≥7/81, so M≥6.

## Why six is impossible

If M=6, then D=7/81 and both bounds are equalities. Thus |μ|=1/9, and every weighted W projection has norm squared exactly 1/81. Its nine coset sums are all ±1, but sum to ±9. They therefore all have the same sign. Each W projection is constant, killing every nonzero Fourier mode whose k(h)≥2 (choose any two killed directions to obtain such a W).

For each selected direction s there is exactly one projective h that kills s and has k(h)=1; this is checked in the same incidence table. So the line projection P_s f now has only its constant mode and a conjugate pair, and depends only on that one h. Each phase of h occurs on nine of the 27 pure s-lines. Consequently the number of monochromatic s-lines is divisible by nine, for every s. This contradicts M=6.

Each pure line contributes either zero or two cut edges, and the 216 pure lines partition the 648 edges, so the lower bound M≥7 is equivalent to an upper bound of 418 cut edges. The replay includes a specific cut with M=12, with counts 1,3,2,0,1,1,2,2 in direction order. No assumption of periodicity enters either bound.

For any triangle selector, at least seven red edges must be deleted to make it bipartite: a witnessing cut leaves at least seven monochromatic pure triangles; each requires deletion of a red edge, and their edge sets are disjoint. This conclusion concerns edge deletion, not vertex deletion.

## Exact replay (Node.js)

```js

const S=[1,3,4,9,10,27,30,37], V=Array.from({length:81},(_,i)=>[1,3,9,27].map(p=>Math.floor(i/p)%3)),m=x=>(x%3+3)%3,enc=v=>v.reduce((s,x,i)=>s+x*3**i,0),neg=x=>enc(V[x].map(z=>m(-z))), plus=(x,y)=>enc(V[x].map((z,i)=>m(z+V[y][i]))),dot=(x,y)=>m(V[x].reduce((s,z,i)=>s+z*V[y][i],0));

const P=V.map((_,x)=>x).filter(x=>V[x].find(Boolean)===1);
const norm=x=>V[x].find(Boolean)===2?neg(x):x;
const G=[[1,3,9,27],[1,20,8,54],[2,6,18,54],[2,10,4,27],[3,1,60,20],[3,27,8,10],[6,2,30,10],[6,54,4,20],[10,2,74,6],[10,27,18,3],[20,1,37,3],[20,54,9,6],[27,3,74,1],[27,10,60,2],[54,6,37,2],[54,20,30,1]].map(B=>V.map(v=>v.reduce((a,z,i)=>plus(a,z===0?0:z===1?B[i]:neg(B[i])),0)));
const line=(a,b)=>[a,b,norm(plus(a,b)),norm(plus(a,neg(b)))].sort((a,b)=>a-b);
const key=x=>x.join(",");
const all=new Map();for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){const p=line(S[i],S[j]);all.set(key(p),p);}
const orbs=[];while(all.size){const p=all.values().next().value,o=new Map();for(const F of G){const Q=p.map(x=>norm(F[x])).sort((a,b)=>a-b);o.set(key(Q),Q);}for(const k of o.keys())if(!all.delete(k))throw Error("sum");orbs.push([...o.values()]);}
const data=P.map(h=>{const k=S.filter(x=>!dot(x,h)).length;return {h,k,b:orbs.map(O=>O.filter(L=>L.every(x=>!dot(x,h))).length)};});
 

const weights=[2,4,3,2,4];
if(orbs.map(o=>o.length).join()!=="4,2,8,4,2"||
data.some(({k,b})=>b.reduce((s,z,i)=>s+z*weights[i],0)>4*(k-1))||
orbs.reduce((s,o,i)=>s+o.length*weights[i],0)!==56)throw Error("dual");
for(const s of S)if(data.filter(({h,k})=>k===1&&!dot(h,s)).length!==1)throw Error("single modes");
const f="101011010010100101110101001100001101001011010110100010010101010101011100001010111", bins=[];
for(const s of S){
 let mono=0;for(let x=0;x<81;x++){const y=plus(x,s),z=plus(y,s);if(x<y&&x<z&&f[x]===f[y]&&f[x]===f[z])mono++;}
 bins.push(mono);
}
if(bins.reduce((s,x)=>s+x,0)!==12)throw Error("witness");
console.log({bins,cut:408});
```
