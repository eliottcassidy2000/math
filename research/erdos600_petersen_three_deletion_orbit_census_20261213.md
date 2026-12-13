# Complete three-deletion repair census for the Petersen fifteen

Start in the atlas's [marked trap register](https://github.com/eliottcassidy2000/each-problem/blob/main/erdos-600/petersen-charts-k33-overlap-register.md) and [endpoint-slot card](https://github.com/eliottcassidy2000/abstract-structures/blob/e5a83b8b7f5b8a81209ff7afbffedb2ccf0b3758/abstract-concepts/paid-graft-parallel-bundle-endpoint-slots.md): keep the actual endpoint of a paid contact, not just its occupied panel. On the [determinant host](https://github.com/eliottcassidy2000/math/commit/c0ba62490742b48a665217b8a39834ff1373f73e) this becomes a six-letter relabeling problem. [Hadamard](https://github.com/eliottcassidy2000/each-problem/commit/e331fe6c1c1511aa10987ce4c615c18abbcd25c4) independently found the seven-edit threshold; [Weil](https://github.com/eliottcassidy2000/math/commit/8298daae8d125f0abac4fba399a4f9f55c759419) independently found the 48-edge triangle repair. The additional result here is the full improving census with at most three deletions, including the necessity of deleting a triangle and the classification of all best outcomes.

## The carrier is the disjoint-pair graph on six letters

The physical Petersen line graph and its five pairing triangles together are exactly KG(6,2). Here is an explicit relabeling: use field F4 with x²+x+1, representative sequence (1,0),(0,1),(1,1),(2,1),(3,1), and within a fiber the nonzero multipliers 1,2,3. The pairs in vector order are
```
12 34 56 | 35 14 26 | 46 13 25 | 45 23 16 | 36 24 15
```
The replay checks all 105 comparisons: two pairs are disjoint iff their vectors are same-fiber distinct or have determinant 1. The action of S6 on two-subsets therefore gives actual host automorphisms. Triangles are partitions into three pairs, and there are 15.

## Exact census

An improving trade deletes host edges D and adds original nonedges I, with |I|>|D|. Each surviving or inserted edge must have one or two common neighbors in the final graph.

| Deletions | Orbits of deletion sets under S6 | Labeled improving trades by number of insertions |
|---:|---:|---|
| 0 | 1 | none |
| 1 | 1 | none |
| 2 | 6 | none |
| 3 | 40 | 4: 4,860; 5: 1,440; 6: 240; more: none |

**The only improving three-deletion sets are the 15 whole triangles.** For a specified deleted triangle there are 324 four-insertion trades, 96 five-insertion trades and 16 six-insertion trades. In particular the best graph with at most three host deletions has 48 edges, and every minimum-edit improvement uses seven edits. The cap-two condition alone is monotone along insertion, but positive support is not: the replay prunes a partial graph only for exceeding cap two, never for an edge still missing its first witness.

For the 16 maximum trades at a fixed triangle: choose one of the two cyclic orders of its three two-subsets, then pick one distinguished letter in each pair. At a source pair, add edges to the two mixed pairs made from its distinguished letter and each letter of the next pair. This produces 2·2³=16 distinct insertion sets; direct replay checks every one, so the census exhausts the possible shape. Permuting six letters acts transitively on these best trades. The fixed host is not a claim about extremizers of Erdős #600.

## Exact replay

```js
const E=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push((1<<i)|(1<<j));
const M=[],O=[],A=Array(15).fill(0);
for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)if(!(E[i]&E[j])){M.push([i,j]);A[i]|=1<<j;A[j]|=1<<i;}else O.push([i,j]);
const pc=x=>{let z=0;for(;x;x&=x-1)z++;return z;};
const flip=([i,j])=>{A[i]^=1<<j;A[j]^=1<<i;};
const lab=a=>Array.from({length:6},(_,i)=>i+1).filter(i=>E[a]>>(i-1)&1).join("");
const perms=(s)=>s.length?s.flatMap((a,i)=>perms(s.filter((_,j)=>j!==i)).map(z=>[a,...z])):[[]];
const keys=new Map(M.map(([u,v],i)=>[15*u+v,i]));
const act=perms([0,1,2,3,4,5]).map(p=>{
 const T=E.map(x=>E.indexOf(p.reduce((z,a,i)=>z|((x>>i&1)<<a),0)));
 return M.map(([u,v])=>keys.get(15*Math.min(T[u],T[v])+Math.max(T[u],T[v])));
});
function check(orphans){
 for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)if((A[i]>>j)&1){
  const c=pc(A[i]&A[j]);if(c>2||orphans&&!c)return false;
 }
 return true;
}
function reps(d){
 const seen=new Set(),rs=[];
 function generate(start,s){
  if(s.length<d){for(let i=start;i<=45-(d-s.length);i++)generate(i+1,s.concat(i));return;}
  if(seen.has(s.join(",")))return;
  const orb=new Set(act.map(p=>s.map(i=>p[i]).sort((a,b)=>a-b).join(",")));
  for(const z of orb)seen.add(z); rs.push([s,orb.size]);
 }
 generate(0,[]);return rs;
}
function search(D){
 for(const i of D)flip(M[i]);
 const c=O.filter(([i,j])=>pc(A[i]&A[j])<=2),h={}, y=[];let visited=0;
 function f(l){
  visited++;
  if(y.length>D.length&&check(true))h[y.length]=(h[y.length]??0)+1;
  for(let i=l;i<c.length;i++){
   flip(c[i]);if(check(false)){y.push(i);f(i+1);y.pop();}flip(c[i]);
  }
 } f(0);
 for(const i of D)flip(M[i]);return [h,visited];
}
const labels="12 34 56 35 14 26 46 13 25 45 23 16 36 24 15".split(" ");
const mul=(a,b)=>{let r=0;for(;b;b>>=1){if(b&1)r^=a;a<<=1;if(a&4)a^=7;}return r;};
const V=[[1,0],[0,1],[1,1],[2,1],[3,1]].flatMap(v=>[1,2,3].map(x=>v.map(y=>mul(x,y))));
for(let i=0;i<15;i++)for(let j=i+1;j<15;j++){
 const det=mul(V[i][0],V[j][1])^mul(V[i][1],V[j][0]);
 const adj=Math.floor(i/3)===Math.floor(j/3)||det===1;
 if(adj!==[...labels[i]].every(c=>!labels[j].includes(c)))throw Error("relabel");
}
let templates=new Set();
const T=["12","34","56"];
const slot=(a,b)=>[a,b].sort().join(":");
for(const dir of [1,2])for(let mask=0;mask<8;mask++){
 const inserts=[];
 for(let i=0;i<3;i++)for(const c of T[(i+dir)%3])
  inserts.push(slot(T[i],[T[i][mask>>i&1],c].sort().join("")));
 const key=inserts.sort().join(",");
 if(templates.has(key))throw Error("duplicate template");templates.add(key);
 const D=M.filter(p=>p.every(v=>T.includes(lab(v)))), J=O.filter(p=>inserts.includes(slot(...p.map(lab))));
 if(D.length!==3||J.length!==6)throw Error("template");
 for(const p of D.concat(J))flip(p);
 if(!check(true))throw Error("bad trade");
 for(const p of D.concat(J))flip(p);
}
for(let d=0;d<=3;d++){
 const R=reps(d),h={};let visited=0,good=[];
 for(const [D,size] of R){const [z,n]=search(D);visited+=n;
  if(Object.keys(z).length)good.push([D.map(i=>M[i].map(lab)),size,z]);
  for(const [k,v] of Object.entries(z))h[k]=(h[k]??0)+v*size;
 }
 console.log({d,orbits:R.length,visited,h,good});
}
```
