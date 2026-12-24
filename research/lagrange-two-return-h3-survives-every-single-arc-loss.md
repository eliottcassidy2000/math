# Two return arcs: all integral vertex and single-arc deletion maps are isomorphisms

Take two copies of the cyclic five-tournament with steps 1,2, on vertices 0,…,4 and 5,…,9. Orient the cross edges from the first copy to the second except for **5→0 and 6→1**. The result is strong after *any one arc deletion* and after *any one vertex deletion*. In integral path homology, the full graph and **all 55 cards** (ten vertex and forty-five single-arc deletions) have H₃=ℤ, and every inclusion into the full graph induces an isomorphism. The arc-deletion cards are digraphs, not tournaments. This strengthens the independently obtained [single-return integral certificate](https://github.com/eliottcassidy2000/each-problem/commit/488dbe75cc5cb80adf40376f8dd5b69e0612c1fc) and [two-return vertex-deletion witness](https://github.com/eliottcassidy2000/each-problem/commit/7a42498e062da29a5cad3d4322cf209748847e55). It does not claim survival under two simultaneous deletions.

Each shore has two arc-disjoint directed Hamilton cycles, from the two steps. Each shore with one vertex removed still has a directed four-cycle. Disjoint return endpoints ensure at least one return remains in either deletion model, and the forward cross edges are abundant. Removing both returns destroys strong connectivity, so the directed edge connectivity is exactly two.

## Why the integer test suffices

Let A_j be the free abelian group on allowed regular j-paths, and R_(j−1) the free group on *all* regular (j−1)-paths (so forbidden rows are retained). Compute the integer ranks of D₃=∂:A₃→R₂, D₄=∂:A₄→R₃ and F₄, the restriction to the forbidden output rows of D₄. Then Z₃ has rank |A₃|−rank D₃ and B₃=image D₄ ∩ A₃ has rank rank D₄−rank F₄. This intersection identity is exact over ℤ: the vanishing forbidden coordinates are exactly the condition that the preimage belongs to Ω₄.

All three eliminations used only unit pivots, with no deferred columns remaining. In particular image D₄ is a direct summand of R₃: projection to its pivot rows is a triangular integer change of basis with diagonal one. Hence H₃=Z₃/B₃ embeds into the free quotient R₃/image D₄ and is torsion-free. The replay gives rank one on each card and the full graph. On the full graph the numerical counts are |A₃|=516, |A₄|=1700, rank Z₃=170, rank D₄=1433, rank F₄=1264.

For each card choose two directed triangles entirely present on their respective shores, whose nine forward cross arcs are also present. The signed concatenation of their directed-edge cycles is a nine-term integral 3-cycle. The search uses the five cyclic triangles on each shore and checks all necessary named arcs, including any deleted arc. Reduce the cycle in the **full graph's** integer D₄ pivot basis. Each of the 55 searches finds a remainder with a coordinate ±1. That coordinate is an integral functional vanishing on the full image, so the image class is primitive in the full H₃. Since both card and full H₃ are infinite cyclic, each inclusion is an isomorphism. For example, on deletion of return edge 5→0 the triangles can be 124 and 785, and on deletion of return edge 6→1 the same pair is available; the independent check in the replay does not require a single pair to work on every card.

## Standalone exact replay (JavaScript)

```js
const result = (function(){
const n=10;
function arc(i,j){if(i===da&&j===db)return false;if(i===j)return false;if((i<5)===(j<5))return [1,2].includes((j-i+5)%5);return (i<5)!==([[0,5],[u,v+5]].some(([a,b])=>(i===a&&j===b)||(i===b&&j===a)));}
function paths(m,skip){let p=Array.from({length:n},(_,i)=>[i]).filter(a=>a[0]!==skip);for(let k=0;k<m;k++)p=p.flatMap(x=>Array.from({length:n},(_,i)=>i).filter(i=>i!==skip&&arc(x.at(-1),i)).map(i=>[...x,i]));return p}
function make(p){return p.map(x=>x.flatMap((_,i)=>{const z=x.filter((_,j)=>i!==j);return z.slice(1).some((v,k)=>v===z[k])?[]:[[z.join(""),i%2?-1n:1n,z.slice(1).every((v,k)=>arc(z[k],v))]]}));}
function eliminate(C,filter=false){const base=[],wait=[];let max=0n;function push(v){for(const [i,col] of base)if(v.has(i)){const a=v.get(i);for(const [j,c] of col){const z=(v.get(j)||0n)-a*c;if(z){v.set(j,z);if(z>max||-z>max)max=z>0n?z:-z;}else v.delete(j);}}
 if(v.size===0)return 0;const pivot=[...v].find(([i,c])=>c===1n||c===-1n);if(!pivot)return 2;const [i,c]=pivot;if(c===-1n)for(const [j,a] of v)v.set(j,-a);base.push([i,v]);return 1;}
for(const col of C){const v=new Map();for(const [i,a,good] of col){if(filter&&good)continue;v.set(i,(v.get(i)||0n)+a);}for(const [i,a] of v)if(!a)v.delete(i);if(push(v)===2)wait.push(v);}
for(let again=true;again;){again=false;for(let i=wait.length-1;i>=0;i--){let z=push(wait[i]);if(z!==2){wait.splice(i,1);if(z)again=true;}}}
return {rank:base.length,left:wait.length,max:String(max),reduce:V=>{const w=new Map(V);pushCheck: for(const [i,col] of base)if(w.has(i)){const a=w.get(i);for(const [j,c] of col){const z=(w.get(j)||0n)-a*c;if(z)w.set(j,z);else w.delete(j);}} return w;}};}


let u=1,v=1,da=-1,db=-1;
const Build=(skip)=>{const D3=make(paths(3,skip)),D4=make(paths(4,skip)),ker=eliminate(D3),Z=D3.length-ker.rank,B=eliminate(D4),bad=eliminate(D4,true);if(ker.left||B.left||bad.left)throw Error('nonunit');return {beta:Z-B.rank+bad.rank,B,bad,Z,n3:D3.length,n4:D4.length}};
const full=Build(-1), rows=[],arcs=[];for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(arc(i,j))arcs.push([i,j]);
const triangles=[];for(let i=0;i<5;i++)triangles.push([i,(i+1)%5,(i+3)%5]);
function wit(skip,A){for(const a of triangles)for(const c of triangles){const b=c.map(x=>x+5);if(a.includes(skip)||b.includes(skip))continue;
 const z=a.flatMap((x,k)=>b.map((y,l)=>[x,a[(k+1)%3],y,b[(l+1)%3]]));
 if(z.some(p=>p.slice(1).some((w,i)=>!arc(p[i],w))))continue;
 // Check all triangles' cross arcs for the chain condition, not only the concatenated paths.
 if(a.some(x=>b.some(y=>!arc(x,y))))continue;
 if([...A.reduce(z.map(p=>[p.join(""),1n])).values()].some(x=>x===1n||x===-1n))return [a,b];
}return null;}
const vrt=[];for(let d=0;d<10;d++){const Q=Build(d);vrt.push([d,Q.beta,Q.B.left,Q.bad.left,wit(d,full.B)]);}
for(const [i,j] of arcs){da=i;db=j;const Q=Build(-1);rows.push([i,j,Q.beta,Q.B.left,Q.bad.left,wit(-1,full.B)]);}
return {full:[full.beta,full.n3,full.n4,full.Z,full.B.rank,full.bad.rank],vrt,rows};

})();
console.log(result);
if(result.full[0]!==1 || result.vrt.length!==10 || result.rows.length!==45 ||
   result.vrt.some(x=>x[1]!==1 || !x[4]) ||
   result.rows.some(x=>x[2]!==1 || !x[5])) throw Error("certificate failed");
```

## Archive routes

* [Binary forest support and omitted branch words](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-forest-support-equivalence-branch-omission.md): an absence can preserve one observable but not another. Here the deletion is a real graph edit and the class must survive its exact chain map.
* [Collinear parallel-class residue obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collinear-demand-parallel-class-residue-obstruction.md): directed redundancy is not just counting two inputs; the return arcs must be placed on separate shores' named endpoints to guarantee vertex robustness.
* [Boolean two-erasure unit signatures](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/boolean-two-erasure-signatures-and-upgrade-gap.md): a unit condition gives genuine integral recovery, unlike rank preservation over one field. Here every boundary pivot and one surviving coordinate are units.
* Random Plasma read [odd_first_visits L303–370](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/odd_first_visits.tex#L303-L370): visitor measures on one canonical ray increase to a component law, unlike the unrelated deletion inclusions here. The analogy is retaining the map, not comparing invariant sizes alone.
