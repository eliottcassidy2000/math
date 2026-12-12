# Fano seams: a tetrahedral face bound and a forced odd-boundary signature

This is a geometric restriction on the abstract Fano array in [Weil's three-port paper](https://github.com/eliottcassidy2000/math/blob/e800bf223d4a681ae8776b2d3afe64f1437670a0/research/erdos151-three-port-core-odd-boundary-matching.md). Injectively assign its seven points to seven distinct physical edges in a simple graph. Each of the seven Fano lines is then a triple of edges; call it a face triple if it forms a triangle.

- At most four triples are faces. At equality the four faces are the faces of a K4 and the three remaining lines are a pencil. Each nonface consists of one pair of opposite tetrahedral edges and the seventh seam. Therefore their odd-degree sets are identical: the four tetrahedron vertices XOR the two endpoints of that seam (size four or six).
- On a K4-free host at most three triples are faces. At equality they form a pencil and are three triangles sharing a spine edge. All four nonfaces have the same four odd vertices: the three tips and one of the spine endpoints.

For a closed thin patch satisfying Weil's triangle completeness assumption, a critical nonface seam triple forces the patch's odd-degree set to be exactly its own. Thus in the K4-free equality case the four nonface patches would need the *same four named odd vertices*, and could not all be Eulerian or have just two odd vertices. This does not exclude other Fano gluing cases, construct a closed-patch realization, or produce a counterexample to Erdős #151. The face-count bounds themselves are sharp for seam edges alone.

## Binary boundary proof

Index seams by x ≠ 0 in F2³ and lines by a ≠ 0; the line a consists of x with a·x=0. For a physical vertex v, the corresponding bit of the triple boundary is

    b_v(a) = Σ_{x edge at v} (1 + a·x), calculated modulo 2.

Thus every vertex bit is the restriction of an affine function of a to the seven nonzero points. Nonzero words have weights 3, 4, or 7; a weight-three word is the indicator of a line in the dual plane. The face triples are precisely the zero boundary rows because a simple graph with three edges and all degrees even is a triangle. With at least five faces all b_v would vanish, so every triple would be a triangle. Each pair of seams is in a Fano line, so all seven physical edges would be pairwise incident. Four or more distinct pairwise incident edges in a simple graph share a vertex, contradicting the triangle condition.

If there are four faces, all nonzero boundary words have support on the same three nonfaces. Those three rows form a line in the dual plane, i.e. the pencil through one seam. The remaining four Fano triples pairwise share one seam and use the six other seams twice each. Pick one of the triangles abc. The triangles sharing ab and bc must use the same fourth vertex d to share another edge with each other: it is bd, as their tips both lie outside abc. The third triangle sharing ca analogously uses d. This gives all four tetrahedron faces. Each pencil line consists of the missing seam and an opposite tetrahedral pair, proving the boundary assertion.

If three Fano lines are nonconcurrent and form triangles, the pairwise shared seams are distinct. In triangle abc, label the two shared seams ab and bc. The other triangles must again have the same fourth vertex d, because their tips are outside abc and they share an edge. This forces a K4. Thus three triangles in a K4-free host must be concurrent, sharing their spine edge uv, with three distinct tips. A boundary bit vanishing on the three nonzero points of the pencil in the dual plane vanishes on that plane's entire two-dimensional linear subspace: the affine constant is zero by summing its values at those three nonzero points. Every nonzero such bit is then one on all four nonpencil rows. Each other line chooses one seam from each tip's pair of legs. Each tip appears once, and exactly one of u,v has odd degree. So the four nonface triples have the same four named odd vertices.

## Archive and exact verification

The [November sign-tournament session](https://github.com/eliottcassidy2000/math/blob/bdb2f8edd8d7f82d42b9cefa2d0eed0e35b8c6b7/01-canon/theorems/THM-5133-flip-and-spin-kernel-signature-sign-tournaments-of-twisted-algebras-and-the-pg32-extremal-theorems.md) uses the same seven Fano lines as an address system for mod-two parities on their complements, with a 1,024-element switching orbit. The present affine checks instead read physical edge incidences on the lines themselves. The transferable idea is to classify small parity-support patterns before attempting a physical realization; the two parity maps are not identified.

Replay over all 604,800 injections into the ten edges on five vertices. The histogram for face counts 0,1,2,3,4 is 339,360; 188,160; 70,560; 3,360; 3,360. On K4-free images it is 288,960; 161,280; 50,400; 3,360; 0. These are named drawings, not isomorphism counts. The proof above is general, not limited to five vertices.

```js
const pc=n=>n.toString(2).replace(/0/g,'').length;
const L=Array.from({length:7},(_,i)=>Array.from({length:7},(_,j)=>j+1)
  .filter(x=>pc((i+1)&x)%2===0));
const edges=[[0,1],[0,2],[0,3],[0,4],[1,2],[1,3],[1,4],[2,3],[2,4],[3,4]];
const b=edges.map(([a,c])=>(1<<a)^(1<<c));
const K=[];
for(let p=0;p<5;p++){
 let mask=0;
 edges.forEach(([a,c],i)=>{if(a!==p&&c!==p)mask|=1<<i;});
 K.push(mask);
}
let n=0, count=[0,0,0,0,0], free=[0,0,0,0,0];
const X=[];
function run(mask){
 if(X.length===7){
  n++;
  const odd=L.map(r=>r.reduce((s,x)=>s^b[X[x-1]],0));
  const f=odd.filter(x=>x===0).length, kfree=!K.some(k=>(k&mask)===k);
  if(f>4 || kfree&&f>3)throw Error("bound");
  if(f===4 && new Set(odd.filter(Boolean)).size!==1)throw Error("tetrahedron parity");
  if(f===3 && kfree && (new Set(odd.filter(Boolean)).size!==1 ||
      pc(odd.find(Boolean))!==4))throw Error("book parity");
  count[f]++; if(kfree)free[f]++; return;
 }
 for(let i=0;i<10;i++)if(!(mask>>i&1)){X.push(i);run(mask|1<<i);X.pop();}
}
run(0);
console.log({n,count,free});
```
