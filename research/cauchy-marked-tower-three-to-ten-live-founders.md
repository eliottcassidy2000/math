# Three through ten live founders in a one-tag permutation tower

Extend the [two-founder threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/00f3e11389a97a949e12aa94320e3227fd3e03e8/abstract-concepts/one-tag-permutation-tower-leaf-budget-holes.md#two-independent-founders-first-coexistence-at-72h1-leaves) and the [disjoint-path enumeration](https://github.com/eliottcassidy2000/math/blob/da3510ca4e76322c00df9807a302f35449d01506/research/hadamard-marked-permutation-tower-full-height-enumerator.md). For each h≥2, the least number of leaves on which k distinct founders can all have descendants merging at round h is M_k·2^(h−1). The exact small-k table is

| k | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| M_k | 7 | 14 | 23 | 33 | 44 | 57 | 71 | 86 | 101 |
| minimal marked type inventories | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 2 | 1 |

At k=3, the three first mergers are four empty types, two copies of (2), and two copies of (3). Their normalized costs are 4,4,6. This starts the packing beyond the independently verified two-founder result.

## Reduction of all heights to one finite search

A founder with source type u and multiplicity a≥2 needs initial parked copies at (a,u), (2,a,u), … through h−1 steps. The path uses a·weight(u)·2^(h−1) leaves; the named source/parked requirements conflict exactly when the paths intersect. This gives a lower bound for every h≥2 by retaining only the first two vertices of each path and minimizing the sum of normalized costs. For a proposed sum at most M, no single path can cost more than M−2(k−1), so enumeration of candidate sources and first multiplicities is finite, with no missing arity lists.

To lift a minimizing solution simultaneously to all heights, separate source vertices from parked rays. Strip leading 2s from each ray's first type to find its core and starting depth. Two distinct rays never intersect exactly when their cores differ. A source never hits a ray exactly when its core differs or its depth lies strictly below the ray's first depth. All minimizers in the table pass both tests. Thus every height-two minimizing path bank extends to every h≥2. Conversely at any height the same normalized cost permits no leaves outside the selected, disjoint paths, so the height-two minimizer enumeration gives the inventory count. The replay checks this without imposing a potentially height-dependent finite cutoff on the ray.

## Exhaustive finite certificate

```js
function lists(n){if(n===1)return [[]];let x=[];for(let i=2;i<=n;i++)if(n%i===0)for(const v of lists(n/i))x.push([i,...v]);return x;}
function fibers(u){let i=0;while(u[i]===2)i++;return [i,u.slice(i).join()];}
function forever(path){
 const rays=path.map(p=>fibers([p.a,...p.u]));
 if(new Set(rays.map(r=>r[1])).size!==rays.length)return false;
 return path.every(p=>{const [d,t]=fibers(p.u);return rays.every(([b,s])=>s!==t||d<b);});
}
const E=[7,14,23,33,44,57,71,86,101], counts=[];
for(let k=2;k<=10;k++){
 let lim=E[k-2], p=[];
 for(let w=1;w<=lim/2;w++)for(const u of lists(w))for(let a=2;a*w<=lim-2*(k-1);a++)p.push({u,a,c:a*w,v:[u.join(),[a,...u].join()]});
 p.sort((a,b)=>a.c-b.c); let min=Infinity,W=[];
 function f(i,path,c,S){if(path.length===k){if(c<min){min=c;W=[]}if(c===min)W.push(path);return}
 for(let j=i;j<p.length;j++){const q=p[j];if(c+(k-path.length)*q.c>Math.min(lim,min))break;
 if(q.v.every(x=>!S.has(x)))f(j+1,[...path,q],c+q.c,new Set([...S,...q.v]));}}
 f(0,[],0,new Set());if(min!==lim||!W.every(forever))throw Error(JSON.stringify({k,min,W}));
 counts.push([k,min,W.length,W.map(a=>a.map(q=>[q.u.join(),q.a]))]);
}
console.log(counts);
```

This concerns independent founder paths with named arity types, not coincidences among arbitrary automorphism groups.
