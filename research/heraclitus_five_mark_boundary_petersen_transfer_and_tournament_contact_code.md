# Five marked points: identical invariant rank, different cyclic descent

## Source ledger: what is and is not being identified

[Andrew Sutherland's independent verification](https://math.mit.edu/~drew/exotic4sphere/) reports separate Lean builds, kernel checks, standard axioms, and comparator passes for the smooth four-dimensional Poincaré counterexample statements. This is the **smooth** assertion, not a counterexample to topological Poincaré. It is also not an identification of the smooth manifolds. The [Alpöge/Claude repository](https://github.com/manolesc/ExoticFourSphere) explicitly describes its construction as different from OpenAI's monopole construction and gives the two gauge groups. [OpenAI's formalization scope](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/lean/docs/381.md) is the existence result via a monopole count, not the exact Yamabe calculation or the separate Khovanov route. The [Khovanov manuscript](https://github.com/openai/math/tree/main/preprints/Exotic-four-spheres-detected-by-Khovanov-homology-December-4-2026) and [Yamabe manuscript](https://github.com/openai/math/tree/main/preprints/The-exact-Yamabe-invariant-of-an-exotic-four-sphere-December-4-2026) are separate sources; no extra claims from those manuscripts are used below. Comparing equivalent existence statements is not comparing witnesses up to diffeomorphism.

The [four-piece square proof draft](https://github.com/aishvar/square-partition/blob/0efbf8065d4fa27acd7cf1801918a9e73d418827/source/README.md) keeps named corner contacts while merging small components, then uses an anisotropic perimeter bound; its arithmetic checks do not verify its geometric proof. The [Paths to the Boundary draft](https://paths-to-the-boundary.gravity42.chatgpt.site/#proof) uses a signed height difference and the intermediate value theorem to force *every* approaching path to meet both barriers. Both motivate keeping the mark and distinguishing some closing lift from impossibility for all lifts. Neither draft is a premise for the next proofs.

The precise common-language carrier is the boundary intersection graph of the **compactification** of the five-point moduli space, not the smooth four-manifold. [Dolgachev–Farb–Looijenga, Figure 2 and the surrounding moduli discussion](https://link.springer.com/content/pdf/10.1007%2Fs40879-018-0231-3.pdf#page=8) describe its Petersen graph: vertices are unordered pairs of five labels; edges join disjoint pairs. Each edge is a matching of four labels, with the fifth a canonical omitted mark. Those are also exactly the unordered **arcs** and the disjoint-arc contacts of a five-vertex tournament.

## Two cyclic actions invisible to invariant rank

For either action the uncovered graph has 10 vertices, 15 edges, and H₁ of rank 6. Let N mean summing all group translates on H₁, and p_* the quotient pushforward.

**Order three.** Rotate 0,1,2 and fix 3,4. Write F={3,4}; A_i for the pair in {0,1,2} missing i; B_i={i,3}, C_i={i,4}. The edges F—A_i, A_i—B_i and A_i—C_i form an invariant spanning tree. The two other edge orbits are B_i—C_(i+1) and B_i—C_(i−1). Fundamental cycles therefore exhibit H₁ as two free copies of Z[C₃]. The quotient graph has four vertices and five edges. Its H₁ has rank two, p_* is onto, and H₁^C₃ / N H₁ is zero. In the free locus (remove F and its edges) the two oriented cycle generators have shifts +1 and −1 modulo 3. A walk that can pass through F can reset that shift: travel to F through the tree and leave on the sheet needed to close. That detour projects to an out-and-back through the leaf, so the projected homology class is unchanged.

**Order five.** Rotate all labels i modulo 5. Put A_i={i,i+1} and B_i={i+2,i+4}. The quotient has two vertices, a bridge from A to B, and two loops. The loops lift as A_i→A_(i+2) and B_i→B_(i+1); the bridge lifts from A_i to B_i. Thus a quotient loop with winding counts (u,v) has a closed lift iff `2u+v≡0 mod 5`. No choice of initial sheet can fix a nonzero shift, and an out-and-back does not change it. The quotient H₁ again has rank two, but p_* has index five. Algebraically contract the lifted bridge orbit and use R=Z[t]/(t⁵−1): the cycle equation is `(t−1)((t+1)x+y)=0`. Its solutions are `y=−(t+1)x+c(1+t+⋯+t⁴)`, so H₁ is R⊕Z. Consequently H₁^C₅ / N H₁ ≅ Z/5. Equivalently invariant cycles push forward to five times the quotient cycle lattice, while the norm cycles push forward to five times the index-five image.

This is an exact arithmetic comparison: the two invariant rational ranks agree, but the integral return test distinguishes them. It is **not** a gauge parity calculation or a statement about surgery.

## The tournament contact code

Choose once an orientation reference for each of the ten label pairs. A tournament is ten signs `s_v=±1`. A named disjoint contact on a Petersen edge uv reads `s_u s_v`. A spanning tree reconstructs all signs from those products up to simultaneous reversal, the tournament's converse. Conversely any disconnected set of observed edges allows an independent sign reversal on one component, so connectedness is necessary. The 15 full products have precisely the cycle-product-one constraints: root-and-propagate proves sufficiency, giving 2⁹ valid words. The parity of edge errors on a cycle is a check on the contact word, not a tournament orientation convention.

Minimum number of contacts: nine without symmetry; nine for a C₃-invariant bank (the tree above); ten for a C₅-invariant bank (take the bridge orbit and either loop orbit). The lower bound ten uses that every C₅ edge orbit has length five and connectivity requires at least nine edges. Symmetry of the bank means its **addresses** are invariant; the signed values still use their labelled orientation references. The full contact code has minimum Hamming distance three and corrects one erroneous contact: flipping a nontrivial subset of vertex signs alters exactly its cut edges. For a cut with at most five vertices on the smaller side, the Petersen graph has no triangles or quadrangles, so the induced edge count gives cut size at least three; a singleton attains it.

There are sixteen C₃-fixed tournaments and none is regular: a fixed vertex has either zero or three outgoing arcs to the rotating triple, plus zero or one to the other fixed vertex. There are four C₅-fixed tournaments, all regular by vertex transitivity. Their two independent signs choose orientations of the two step classes. Thus an ordinary score read cannot replace the named contacts, just as quotient rank does not recover the integral return mark.

## Weighted interface version

Give each contact a nonnegative price constant along its orbit, and require an invariant bank that reconstructs up to converse. For C₃ let a,b,c be the per-edge prices of F—A, A—B, A—C and d,e those of the two B—C orbits. The exact minimum is `3(a+min(b+c, b+min(d,e), c+min(d,e)))`: take the mandatory leaf orbit and the cheapest spanning tree on the remaining three quotient vertices. Such a quotient tree lifts connected because every sheet can reach F; conversely a disconnected quotient cannot lift connected. For C₅ the bridge is mandatory and one of the two loop orbits suffices, giving `5(bridge price + min(loop prices))`; the nonzero loop shifts generate the full five-cycle of sheets. The prices are arbitrary graph interface costs, not perimeter measurements. This is the limited discrete transfer of keeping labelled contacts while minimizing their total cost, as opposed to importing the square draft's metric argument.

## Replay

This checks the quotient sizes, exact index of pushforward by gcd of all two-by-two minors, and invariant tournament counts by enumerating all 1,024 tournaments.

```js
const V=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)V.push([i,j]);
const E=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!V[i].some(x=>V[j].includes(x)))E.push([i,j]);
const key=(i,j)=>i<j?[i,j].join(","):[j,i].join(",");
const eId=new Map(E.map(([i,j],k)=>[key(i,j),k]));
function tree(n,edges){
 const adj=Array.from({length:n},()=>[]);
 edges.forEach(([a,b],k)=>{adj[a].push([b,k,1]);adj[b].push([a,k,-1]);});
 const seen=new Set([0]),queue=[0],t=new Set();
 for(const u of queue)for(const [v,k] of adj[u])if(!seen.has(v)){seen.add(v);queue.push(v);t.add(k);}
 if(seen.size!==n)throw Error("not connected");
 const chords=edges.map((_,i)=>i).filter(i=>!t.has(i));
 function path(a,b){const q=[[a,[]]],s=new Set([a]);for(const [u,P] of q){if(u===b)return P;
  for(const [v,k,sg] of adj[u])if(t.has(k)&&!s.has(v)){s.add(v);q.push([v,[...P,[k,sg]]]);}}}
 return {chords,path};
}
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function calc(p){
 const f=V.map(v=>V.findIndex(w=>key(...v.map(i=>p[i]))===key(...w)));
 let vn=[],n=0;
 for(let i=0;i<10;i++)if(vn[i]===undefined){let j=i;do{vn[j]=n;j=f[j];}while(j!==i);n++;}
 const edges=[],Eo=[],sg=[],Q=[];
 for(let i=0;i<E.length;i++)if(Eo[i]===undefined){
   let [a,b]=E[i];const tag=Q.length;Q.push([vn[a],vn[b]]);
   while(Eo[eId.get(key(a,b))]===undefined){const k=eId.get(key(a,b));Eo[k]=tag;sg[k]=a<b?1:-1;[a,b]=[f[a],f[b]];}
 }
 const t=tree(10,E),q=tree(n,Q),pro=[];
 for(const k of t.chords){const [a,b]=E[k],C=[[k,1],...t.path(b,a)];pro.push(q.chords.map(e=>C.reduce((s,[j,c])=>s+(Eo[j]===e?c*sg[j]:0),0)));}
 let index=0;for(const A of pro)for(const B of pro)index=gcd(index,A[0]*B[1]-A[1]*B[0]);
 let fixed=0,regular=0;
 for(let mask=0;mask<1024;mask++){
  const edge=(i,j)=>{const k=V.findIndex(w=>key(i,j)===key(...w));return ((mask>>k)&1)^(i>j?1:0);};
  if(!V.every(([i,j])=>edge(i,j)===edge(p[i],p[j])))continue;fixed++;
  if(p.every((_,i)=>p.reduce((s,_,j)=>s+(i===j?0:edge(i,j)),0)===2))regular++;
 }
 return [n,Q.length,index,fixed,regular];
}
console.log(JSON.stringify([calc([1,2,0,3,4]),calc([1,2,3,4,0])]));

```
