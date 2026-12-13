# The Petersen fixed-triangle repair complex is a wedge of 63 two-spheres

Start with the [fixed-triangle reconfiguration atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/7446035b73cb258ad5d2f6642a73c03d5d9b11ca/abstract-concepts/petersen-farey-cap-two-minimum-deletion-trade.md). Its graph of moves at a fixed profit floor is not the topology of the full downset. Here a vertex is a candidate insertion and a face is a set of simultaneous insertions legal after sacrificing one old triangle of KG(6,2).

**Result.** This 24-vertex complex collapses by 340 elementary free-face moves to a simply connected 2-complex with 24 vertices, 180 edges and 220 triangles. It is therefore homotopy equivalent to a wedge of **63 two-spheres**. In particular its reduced integral homology is free and supported in degree two. This does not remove the positive-profit move barrier and is not an extremal statement about Erdős #600.

**Carrier and proof.** Label the graph vertices by the pairs of six ground labels, and join disjoint pairs. Sacrifice the triangle on 01,23,45. An edge to be inserted must have at most two common neighbors after the deletion; there are 24 candidates. Original retained edges still have a triangle, and each candidate already has a triangle if inserted alone. Thus the only obstruction under further insertions is exceeding two pages; the feasible sets form a downset. Enumeration gives face counts 24,180,464,324,96,16. At each dimension from five down through three, repeatedly remove a maximal simplex and a codimension-one face it alone contains. The replay verifies that all higher simplices disappear.

For the fundamental group of the collapsed core, contract a spanning tree. Every triangle with two already trivial edges makes the third edge trivial in the tree presentation of the fundamental group. Starting with the lexically greedy spanning tree, this procedure kills all 157 remaining edges. The Euler characteristic is 24−180+220=64, hence H₂ is free of rank 63. Represent a basis by maps from S² using Hurewicz; their wedge is a homology equivalence between simply connected CW complexes, hence a homotopy equivalence.

```js
const V=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)V.push((1<<i)|(1<<j));
const A=new Uint32Array(15), E=[],M=[];
function flip(i,j){A[i]^=1<<j;A[j]^=1<<i;}
function pc(m){let c=0;for(;m;m&=m-1)c++;return c;}
function chk(x){if(!x)throw Error("certificate failure");}
for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)if(V[i]&V[j])M.push([i,j]);else{
  E.push([i,j]);flip(i,j);
}
for(const e of [[0,9],[0,14],[9,14]])flip(...e);
const c=(i,j)=>pc(A[i]&A[j]);
const F=M.filter(e=>c(...e)<=2),R=new Set();
chk(F.length===24&&F.every(e=>c(...e)>0));
function add(i,S){
  if(i===F.length){R.add(S);return;}
  add(i+1,S);
  const [u,v]=F[i],I=A[u]&A[v];if(pc(I)>2)return;
  for(let j=0;j<15;j++)if((I>>j&1)&&(c(u,j)>=2||c(v,j)>=2))return;
  flip(u,v);add(i+1,S|(1<<i));flip(u,v);
}
add(0,0);
function hist(){const h=Array(7).fill(0);for(const s of R)h[pc(s)]++;return h.join();}
chk(hist()==="1,24,180,464,324,96,16");
function sub(s){let L=[];for(let a=s;a;a&=a-1)L.push(s^(a&-a));return L;}
let collapses=0;
for(let k=6;k>=4;k--){
  for(;;){
    const count=new Map;
    for(const s of R)if(pc(s)===k)for(const q of sub(s))
      count.set(q,count.has(q)?0:s);
    const f=[...count].find(([q,s])=>s);
    if(!f)break;
    chk(R.delete(f[0])&&R.delete(f[1]));collapses++;
  }
  chk([...R].every(s=>pc(s)<k));
}
chk(collapses===340&&hist()==="1,24,180,220,0,0,0");
const edges=[...R].filter(s=>pc(s)===2).sort((a,b)=>a-b);
const triangles=[...R].filter(s=>pc(s)===3).sort((a,b)=>a-b);
const P=Array.from({length:24},(_,i)=>i),root=i=>i===P[i]?i:(P[i]=root(P[i]));
const killed=new Set();
for(const e of edges){
  const x=root(31-Math.clz32(e&-e)),y=root(31-Math.clz32(e^(e&-e)));
  if(x!==y){P[x]=y;killed.add(e);}
}
chk(killed.size===23);
for(let changed=true;changed;){
  changed=false;
  for(const t of triangles){
    const U=sub(t).filter(e=>!killed.has(e));
    if(U.length===1){killed.add(U[0]);changed=true;}
  }
}
chk(killed.size===180);
```
