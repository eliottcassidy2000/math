# The cyclic Petersen repair complex and its forgetful cofiber

Use the [unmarked homotopy calculation](https://github.com/eliottcassidy2000/math/blob/5bbf9a22f9e40ff9d7ec85e8a5ad3c0148d9b46f/research/petersen-fixed-triangle-repair-complex-wedge-of-spheres.md) and the [orientation obstruction atlas](https://github.com/eliottcassidy2000/math/blob/5b811d3f3e5f98d82cf0032baffdff1166243b84/research/erdos600_doily_cyclic_repair_hyperedges_and_frozen_reconfiguration_20261213.md). Both complexes fix the same deleted Petersen triangle. Write U for feasible sets of unmarked insertions and C⊆U for those admitting **some** orientation under which every present triangle is cyclic. C does not remember an actual orientation assignment, so this is not the frozen-arrow state space.

**Result.** U ≃ ∨₆₃ S², C ≃ ∨₁₂₇ S², and the quotient U/C ≃ ∨₆₄ S³. The inclusion surjects on integral H₂ and has a free kernel of rank 64. With suitable bases on the wedges it is homotopic to keeping 63 spheres and pinching off 64. Thus the orientability test, despite rejecting faces, creates precisely 64 independent extra two-dimensional classes. It does not create a fundamental-group obstruction.

## Certificate

The cyclic simplex counts by cardinality are (1,24,180,440,156). For a triangle on named vertices a<b<c, the forward arrow bits obey x_ab=x_bc≠x_ac. These are necessary and sufficient linear parity constraints for cyclicity of every triangle together, so the test is exact for existence of an orientation. The 156 tetrahedra admit successive elementary collapses using a unique triangle face. The remaining 2-complex has 24 vertices, 180 edges and 284 triangular faces. Its lexically greedily chosen spanning tree and triangle relations kill all 157 other edge generators of π₁. Euler characteristic 128 and the simply connected two-dimensional presentation give the wedge statement by Hurewicz and the homology form of Whitehead's theorem.

For the relative map, U and C agree on all vertices and edges. There are 24 triangles in U absent from C. Each missing triangle occurs in a tetrahedron of U whose *other three* triangular faces belong to C. Thus each relative 2-generator is itself the signed relative boundary of one 3-generator. This gives H₂(U,C)=0 integrally without any rank calculation over a finite field. The long exact sequence of the pair and the known wedges give H₃(U,C)=Z⁶⁴, all other reduced relative groups zero. The quotient by the connected subcomplex C is simply connected (van Kampen); H₂=0 makes it 2-connected by Hurewicz. Represent a basis of H₃ by maps of S³ and apply Whitehead to obtain the claimed cofiber. This certifies a topology of feasible sets, not a global Erdős #600 gap.

## Replay

Use the code in the unmarked homotopy note through `add(0,0)`, before making its collapses; it produces the 15-site surviving adjacency `A`, the list `F` of 24 candidates, and the set `R` of feasible masks. Append the following independent orientation and relative calculation.

```js
const U=new Set(R);
function sub(s){const L=[];for(let a=s;a;a&=a-1)L.push(s^(a&-a));return L;}
function cyclic(m){
 const G=A.slice();
 for(let i=0;i<F.length;i++)if(m>>i&1){const [a,b]=F[i];G[a]|=1<<b;G[b]|=1<<a;}
 const p=Array.from({length:225},(_,i)=>i),d=Array(225).fill(0);
 function find(x){if(p[x]!==x){const z=p[x];p[x]=find(z);d[x]^=d[z];}return p[x];}
 function join(a,b,v){const x=find(a),y=find(b);if(x===y)return (d[a]^d[b])===v;
 p[x]=y;d[x]=d[a]^d[b]^v;return true;}
 for(let a=0;a<15;a++)for(let b=a+1;b<15;b++)if(G[a]>>b&1)
 for(let c=b+1;c<15;c++)if((G[a]&G[b])>>c&1)
   if(!join(a*15+b,b*15+c,0)||!join(a*15+b,a*15+c,1))return false;
 return true;
}
const C=new Set([...U].filter(cyclic)),K=new Set(C);
function hist(S){const L=Array(7).fill(0);for(const s of S)L[pc(s)]++;return L.join();}
chk(hist(C)==="1,24,180,440,156,0,0");
let n=0;
for(;;){
 const M=new Map;for(const t of K)if(pc(t)===4)for(const q of sub(t))M.set(q,M.has(q)?0:t);
 const f=[...M].find(([q,t])=>t);if(!f)break;
 K.delete(f[0]);K.delete(f[1]);n++;
}
chk(n===156&&hist(K)==="1,24,180,284,0,0,0");
const p=Array.from({length:24},(_,i)=>i),root=i=>i===p[i]?i:(p[i]=root(p[i]));
const known=new Set();
for(const e of [...K].filter(s=>pc(s)===2).sort((a,b)=>a-b)){
 const x=root(31-Math.clz32(e&-e)),y=root(31-Math.clz32(e^(e&-e)));
 if(x!==y){p[x]=y;known.add(e);}
}
chk(known.size===23);
const triangles=[...K].filter(s=>pc(s)===3).sort((a,b)=>a-b);
for(let changed=true;changed;){
 changed=false;for(const t of triangles){const F=sub(t).filter(q=>!known.has(q));
 if(F.length===1){known.add(F[0]);changed=true;}}
}
chk(known.size===180);
const rel=[...U].filter(s=>!C.has(s));
const tet=rel.filter(s=>pc(s)===4),missing=rel.filter(s=>pc(s)===3);
chk(missing.length===24&&missing.every(q=>tet.some(t=>{
 const D=sub(t).filter(x=>!C.has(x));return D.length===1&&D[0]===q;
})));
```
