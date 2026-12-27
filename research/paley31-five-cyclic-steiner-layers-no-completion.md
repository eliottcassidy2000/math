# No Paley31 Steiner resolution extends a five-layer cyclic bank

The [cyclic pentagon result](https://github.com/eliottcassidy2000/each-problem/commit/f3075e2fcaff84ad41a3d546cf7ece4119bfd84f) gives five as the maximum number of cyclic Steiner layers, and identifies all maximal banks. This finite follow-up asks if any of those banks can be extended by three further Steiner layers, with no symmetry requirement on the added layers.

## Reducing the residual bank

The five shared distinct-difference triples are exhausted in every maximal cyclic bank. For each of the other fifteen distinct-difference triples, exactly one of its two cyclic orders remains, independently. Each order represents all 31 translates of one triangle. Thus the possible residual designs are parameterized by 15 bits, independent of the five choices that distinguish the assignments of shared orbits to the already used layers.

Multiplying all vertex labels by a nonzero square preserves the Paley orientation, permuting the fifteen difference triples. On each triple the bit flips exactly when the induced permutation of the three sorted increments is odd. Negating all vertex labels is an isomorphism of the underlying triangle supports onto those of the complementary order bank: reversing the oriented traversal in the image puts the increments back among the squares, with opposite cyclic order. Thus a common flip of all fifteen bits also preserves colorability. The replay verifies closure on the fifteen triples and normalizes the bank by these two operations.

## Why ordinary three-colorability is exact

A residual variable is a named translated triangle. For each of the 465 physical pairs, there are precisely three residual variables using it, checked by the replay. These three must get all three colors. Equivalently, join triangle variables that use a common pair and ask for a proper three-coloring. There is no invariance restriction on colors or on their assignment. A solution would be three genuine Steiner systems on the named vertices.

For each representative mask, fix the three distinct colors at the first physical pair (permutation of colors is harmless). Propagate each singleton domain by deleting its color from adjacent domains; if domains conflict, backtrack. Choose a two-color domain before a three-color domain, and branch over every remaining option. The search has no cutoff and no probabilistic test. Its choices and conventions are deterministic.

The exact result is **zero completions**. All 32,768 direction patterns reduce to 1,096 representatives; every one is unsatisfiable, in 1,469,123 recursive nodes altogether. The largest search is 5,874 nodes, on representative 952. Thus a full Paley31 resolution, if one exists, has **at most four cyclic layers**.

There is a companion check for Paley19. A full bank containing two cyclic layers would leave exactly the nine repeated-step orbits (a,a,−2a). Its residual graph has 171 triangle variables and 171 physical pairs. The same exact three-color test, using the first size-two domain instead of the extra tie-break, takes nine recursive nodes and finds no solution. Thus a full Paley19 resolution, if one exists, has **at most one cyclic layer**.

Neither result excludes resolutions with fewer cyclic layers. The final check below confirms the exact census and throws if a purported no-colorability claim fails.

```javascript
const p=31; const Q=[...new Set(Array.from({length:15},(_,i)=>(i+1)**2%p))].sort((a,b)=>a-b),T=[];for(let a of Q)for(let b of Q)if(b>a)for(let c of Q)if(c>b&&(a+b+c)%p===0)T.push([a,b,c]);
const sh=[[1,5,25],[2,10,19],[4,7,20],[8,9,14],[16,18,28]].map(t=>t.toString());const O=T.filter(t=>!sh.includes(t.toString()));
const actions=Q.map(q=>O.map(t=>{let a=t.map(x=>x*q%p),parity=0;for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)parity^=+(a[i]>a[j]);a.sort((x,y)=>x-y);let j=O.findIndex(v=>v.toString()===a.toString());if(j<0)throw Error([q,a]);return [j,parity]}));
const seen=new Uint8Array(1<<15),reps=[];for(let b=0;b<(1<<15);b++)if(!seen[b]){reps.push(b);for(let act of actions){let w=0;act.forEach(([j,z],i)=>w|=((b>>i&1)^z)<<j);seen[w]=seen[w^32767]=1;}}
const build=(bits)=>{let E=Array.from({length:465},()=>[]);for(let i=0;i<15;i++){let [a,b,c]=O[i];if(bits>>i&1)[b,c]=[c,b];for(let t=0;t<31;t++){let v=31*i+t;[31*Q.indexOf(a)+t,31*Q.indexOf(b)+(t+a)%31,31*Q.indexOf(c)+(t+a+b)%31].forEach(e=>E[e].push(v));}}return E};
const pc=[0,1,1,2,1,2,2,3];
function solve(E){let adj=Array.from({length:465},()=>[]);for(let e of E){if(e.length!==3)throw Error(e);for(let v of e)for(let w of e)if(v!==w)adj[v].push(w);}let calls=0;const init=new Uint8Array(465).fill(7);E[0].forEach((v,i)=>init[v]=1<<i);
function spread(S,q){for(let i=0;i<q.length;i++){let v=q[i];for(let w of adj[v])if(S[w]&S[v]){if(S[w]===S[v])return false;S[w]^=S[v];if(pc[S[w]]===1)q.push(w)}}return true}
function rec(S){++calls;let v=-1,b=-1;for(let i=0;i<465;i++)if(pc[S[i]]===2){let k=0;for(let j of adj[i])if(pc[S[j]]===2)k++;if(k>b){v=i;b=k}}if(v<0)v=S.indexOf(7);if(v<0)return S;for(let bit of [1,2,4])if(S[v]&bit){let C=S.slice();C[v]=bit;if(spread(C,[v])){let r=rec(C);if(r)return r}}return null}
let r=spread(init,E[0].slice())?rec(init):null;return {calls,r:r&&Array.from(r)}}
let total=0,largest=0,nb=0,maxb=-1;for(let b of reps){let x=solve(build(b));total+=x.calls;nb++;if(x.calls>largest){largest=x.calls;maxb=b}if(x.r){throw Error("unexpected coloring "+b)}}if(reps.length!==1096||nb!==1096||total!==1469123||largest!==5874||maxb!==952)throw Error("census mismatch");
console.log({reps:reps.length,nb,total,largest,maxb});
{
const Q=[...new Set(Array.from({length:9},(_,i)=>(i+1)**2%19))].sort((a,b)=>a-b);
const E=Array.from({length:171},()=>[]);
for(let i=0;i<9;i++){
  const a=Q[i],c=(38-2*a)%19;
  for(let t=0;t<19;t++){
    const v=19*i+t;
    [19*i+t,19*i+(t+a)%19,19*Q.indexOf(c)+(t+2*a)%19].forEach(e=>E[e].push(v));
  }
}
const pc=[0,1,1,2,1,2,2,3];
function solve(E){let adj=Array.from({length:171},()=>[]);for(let e of E){if(e.length!==3)throw Error(e);for(let v of e)for(let w of e)if(v!==w)adj[v].push(w);}let calls=0;const init=new Uint8Array(171).fill(7);E[0].forEach((v,i)=>init[v]=1<<i);
function spread(S,q){for(let i=0;i<q.length;i++){let v=q[i];for(let w of adj[v])if(S[w]&S[v]){if(S[w]===S[v])return false;S[w]^=S[v];if(pc[S[w]]===1)q.push(w)}}return true}
function rec(S){++calls;let v=S.findIndex(x=>pc[x]===2);if(v<0)v=S.indexOf(7);if(v<0)return S;for(let bit of [1,2,4])if(S[v]&bit){let C=S.slice();C[v]=bit;if(spread(C,[v])){let r=rec(C);if(r)return r}}return null}
let r=spread(init,E[0].slice())?rec(init):null;return {calls,r:r&&Array.from(r)}}

const r=solve(E);
if(r.r||r.calls!==9)throw Error("Paley19 census mismatch");
console.log({Paley19:r.calls});
}
```
