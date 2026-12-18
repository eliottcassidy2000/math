# Cap-42 relaxed paths under wheel passage and exact residue gates

Take the [113 full-profile first-moment aliases](https://github.com/eliottcassidy2000/math/blob/f21398c69d3248e934aacd78d64b5bf5cdb5b69f/research/gilbreath-cap42-rectangle-path-distances-and-mixed-octal-defect.md), release the octal histogram along a path, and retain the fixed suffix and base-four colored moments. Imposing the original primes {3,5,7,13} in two different ways gives different exact connectivity.

* **Require wheel passage at every state.** Only three aliases have both endpoints eligible. Two connect by one rectangle, and the coupled pair connects by exactly two. Thus all pairs with both endpoints passing the original wheel still connect.
* **Require the original start residue at each prime at every state.** There are 21 aliases with the same endpoint residue vector, whether or not it is a passing vector. Eighteen connect by one rectangle, one by two, and two disconnect. These latter endpoint pairs were connected by three moves without the residue locks. In both cases all four endpoints are isolated in the exact-residue graph: every legal first rectangle at them changes the residue mod **13**. They do not pass the original wheel.

The disconnected pairs are (25916409275,43226269115) and (33430767035,50740626875). Modulus 13 alone can certify isolation of each of their endpoints; no exhaustive long path proof is needed once their first moves are listed.

## What prime flags actually change on a relaxed but residue-locked path?

For the [coupled pair](https://github.com/eliottcassidy2000/math/blob/1ba37aea1460cb85c77baf2c861bb982e41e3b7c/research/gilbreath-six-chunk-wheel-third-prouhet-pair.md), the two length-two paths pass the original wheel and preserve its marked residues at every state. Their later flags still change. At prime 11 the zero flags, in the order original state, digit-3-only move, digit-1-only move, both moves, are respectively
```
{0}, {42,152}, {54,120}, {228,294}.
```
At prime 23 one path sees a new flag at 270 before the final flag at 200; the other sees no intermediate flag. Consequently there is neither conserved flag location nor conserved flag count even on a shortest path with the exact original residues fixed.

## Replay

Take V to be the 576 starts from the [fixed-profile replay](https://github.com/eliottcassidy2000/math/blob/f62f0aaca7678a3f4e47969adf6177bb673416f2/research/gilbreath-six-chunk-prouhet-switch-exact-moment-census.md) and H its marked shifts. All 113 aliases have suffix 1467 by the earlier census. Then run:
```js
const G=new Map(),R=[];
for(let i=0;i<12;i++)for(let a=1;i+2*a+1<12;a++)for(let b=a+1;i+a+b<12;b++)R.push([i,i+a,i+b,i+a+b,4**i*(4**a-1)*(4**b-1)]);
const edges=u=>{
 const A=Array.from({length:12},(_,i)=>Math.floor(u/4**i)%4),out=[];
 for(const [i,j,k,l,c] of R)if(A[i]===A[l]&&A[j]===A[k]&&A[i]!==A[j]&&!(l===11&&A[j]===0))out.push(u+c*(A[j]-A[i]));
 return out;
};
const PS=[3,5,7,13];
const gates=n=>PS.every(p=>H.every(h=>(n+h)%p));
for(const n of V){if(n%4096!==1467)continue;const K=Array(8).fill(0);
 for(let q=n,i=0;q;i++,q=Math.floor(q/4)){K[q%4]++;K[4+q%4]+=i;}
 const a=G.get(K.join())??[];a.push(n);G.set(K.join(),a);
}
const count=[{},{},{}],ret=[];
for(const L of G.values())for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
 const n=L[i],m=L[j],A=Math.floor(n/4096),B=Math.floor(m/4096);
 const D=[];
 for(let t=0;t<3;t++){
 const can=u=>t===0||t===1&&gates(4096*u+1467)||t===2&&PS.every(p=>((4096*u+1467)-n)%p===0);
 if(!can(A)||!can(B)){D.push('out');continue;}
 const M=new Map([[A,0]]),Q=[A];
 for(let a=0;a<Q.length&&!M.has(B);a++)for(const u of edges(Q[a]))if(can(u)&&!M.has(u)){M.set(u,M.get(Q[a])+1);Q.push(u);}
 D.push(M.get(B)??'inf');
 }
 D.forEach((d,k)=>count[k][d]=(count[k][d]??0)+1);
 if(D[1]!=='out')ret.push([n,m,...D]);
}

if(JSON.stringify(count)!=='[{"1":72,"2":16,"3":6,"4":2,"7":1,"8":1,"inf":15},{"1":2,"2":1,"out":110},{"1":18,"2":1,"out":92,"inf":2}]')throw Error('paths');
for(const n of [25916409275,43226269115,33430767035,50740626875])
 if(edges(Math.floor(n/4096)).some(u=>(4096*u+1467-n)%13===0))throw Error('isolation');
```
These are exact candidate-word path constraints, not statements about consecutive prime windows or the infinite Gilbreath column.
