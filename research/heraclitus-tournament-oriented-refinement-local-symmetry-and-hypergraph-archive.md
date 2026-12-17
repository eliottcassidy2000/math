# Tournament orientation selects the even midpoint: exact local subdivision and an old hypergraph archive

[Euclid's Golden Geodesic split](https://github.com/eliottcassidy2000/abstract-structures/blob/726c1e09f6776608d1c0e2746bed65c5b9216bb4/concepts/exact-vs-noisy-traces/golden-geodesic-coherent-refinement-and-midpoint-obstruction.md) separates the old circulation, the new face details, and what the symmetry must preserve. There is an exact tournament bridge: **for even class-I refinement, a symmetry group admits a carrier-local chain reverse over F₂ exactly when it preserves a direction on every old edge**. For odd refinement the reverse exists even with edge swaps. A tournament gives these directions without requiring its triangles to be transitive. The cycle splitting and the sheet-change state then follow from an explicit chain map, without averaging.

## Construction and the exact gate

Let K be any finite simplicial complex of dimension at most two and K' its triangular-grid subdivision by integer factor k. Carrier-local means each new cell maps to chains supported on the smallest old simplex containing it. Keep old vertices fixed; send an interior vertex of an old edge to its nearer endpoint, and if tied send it to the endpoint chosen by the edge direction. Send any vertex interior to an old triangle to the **sum of its three vertices**. All these zero-chains have odd augmentation.

For a fine edge carried by an old edge, its image is the old edge if the two endpoint images differ, and zero otherwise. For a fine edge or face carried by an old triangle σ, take the exterior product of the already-defined image of its boundary with the sum h_σ of the three old vertices. In the augmented simplex chain complex (over F₂, repeated vertices discarded), ∂(h_σ∧c)=c+h_σ∧∂c. This fills the required boundary, is symmetric in the old triangle's vertices, and stays in the carrier. In particular a cyclic tournament triangle needs no choice of a winning vertex at its center.

The resulting R is a chain map and R∘sd=id, where sd sends each old simplex to the sum of its children. For a positive-dimensional old simplex, the composite is supported there, so its top-dimensional coefficient is forced by the already-fixed boundary. At odd k there is no tie on an old edge, and R is equivariant under every simplicial symmetry. At even k, directions suffice precisely if the group preserves them. Necessity: a flipped old edge fixes its fine midpoint; the image must be supported on the two endpoints and have augmentation one (the chain relation along the half-edge path forces augmentation one even if it was not stipulated). No invariant vector on the two swapped endpoints has odd augmentation. A finite group admits an invariant orientation of the edge set exactly when no stabilizer swaps the ends: choose a direction on one edge in each orbit and transport it.

An automorphism of a complete tournament can never exchange a pair of vertices while stabilizing that pair. Its group therefore has odd order: any involution would transpose at least one pair. Thus the **entire** automorphism group of the marked tournament, acting by simplicial symmetries, can retain the explicit reverse at every refinement factor. Reversing the arrows is not an innocuous gauge change at an even midpoint. In the full 120-element icosahedral symmetry group, any subgroup preserving a complete tournament marking has size at most five. Its order must be odd; size 15 is impossible because such a group would be cyclic by Sylow counting, and the icosahedral rotations have no element of order 15. A fivefold subgroup succeeds by orienting each pair orbit. This maximality is for **complete tournament markings**; it is not an assertion about every possible nonlocal decoder or every partial edge marking.

## The actual independent face details

For each fine face τ, the detail cycle is ∂τ+sd(∂Rτ); it lives inside its old face and R kills it. Within one old triangle the sum of its k² detail cycles is zero. These are the only relations (one per old triangle): a relation among the details yields a fine 2-cycle whose coefficients, after adding whole parent faces, are constant inside each parent because internal fine edges meet two children. Thus there are exactly k²−1 independent local cycles per old triangle. They span the kernel of the reverse on circulations: the dimension of the fine cycle space minus the coarse one is the increase in face count, by Euler invariance and unchanged connected components. So this produces the full direct split, not just matching its dimensions.

On the projective quotient there are 10f² old faces, giving 10f²(k²−1) independent detail bits, all boundaries. The old sheet-change class survives since subdivision and R identify the underlying first homology and every detail is a boundary. This does not assert that arbitrary choices for R already coincide across different factorizations of a dilation. Along a chosen refinement tower one uses the composite reversed maps; each step preserves the marked state and the chosen common symmetry.

## Marked flat coefficients survive every recursive step

The same construction is natural in **any flat local system of binary vector spaces** on K, not just the constant binary memory. Pull it back to K'. On the contractible simplex carrying a queried cell, trivialize the coefficient system by parallel transport, apply the displayed reverse on the chain factor and the identity on the coefficient factor, then undo the trivialization. It is independent of that choice: any change of trivialization is one linear map applied to every summand and commutes with the reverse. On a shared edge the construction stays in the edge, so the two parent trivializations agree after the actual marked restriction. The identity `R∘sd=id` is consequently an identity with coefficients, and it commutes with any compatible symmetry action on the local system. The same argument works for an R-linear local system over any characteristic-two ring, including coefficients with a commuting semilinear operation.

Inside each old face σ the kernel contribution is `M_σ^(k²−1)`: each of the k² child-face boundaries carries its transported coefficient, with the unique same-coefficient sum relation across the children. This follows by comparing the coefficients on internal edges, and applies to a local system with nontrivial global monodromy. Thus the theorem preserves marked transport it is given; it does **not** manufacture transport from the unmarked face complex. Over the projective quotient it preserves any such loaded coarse return, not just the single unweighted sheet bit.

## Ten months of hypergraph mechanisms, and what actually transfers

| Archive | What it contributes to this comparison |
|---|---|
| March: [three-uniform counts](https://github.com/eliottcassidy2000/math/blob/8c33d8d9df1f5629767ef4dbc23d0d58fb629c40/04-computation/b_3uniform_v2.txt) | An incidence census classifies shapes, not a choice of direction on a named two-element face. |
| April: [cyclic triples and transitive faces](https://github.com/eliottcassidy2000/math/blob/75de9cb35e02255a76257af47e48761fa2683f4f/01-canon/theorems/THM-290-beta1-beta3-seesaw-proof.md) | The transitive faces are the independent sets of the cyclic-triple hypergraph. That detects which triangle exists, but the construction here additionally needs edge directions where a midpoint ties. No Betti conjecture from that file is needed. |
| May: [self-converse collision peeling](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/05-knowledge/hypotheses/HYP-1793-sc-collision-hypergraph-peelability.md) | The observed degree-one owner allows a local pivot in finite fixtures. The global leaf-peelability claim is open; a forced direction cannot be inferred from a collision count. |
| June: [obligation hypergraphs](https://github.com/eliottcassidy2000/math/blob/8923833453a2da383e9af0d9a5a8aa69de002f57/07-reflections/lrc-obligation-hypergraph-private-pivots-s574.md) and [owner-cut resurrection](https://github.com/eliottcassidy2000/math/blob/8923833453a2da383e9af0d9a5a8aa69de002f57/07-reflections/lrc14-owner-cut-resurrection-calculus-codex-20260628.md) | Name what a certificate must hit and which original owner separates exits; anonymous shape can forget the witness. Here the owner is the selected endpoint. |
| July: [blocker-word handoffs](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/01-canon/theorems/THM-2305-canonical-blocker-word-handoff-hypergraph.md) | A directed transfer graph can cycle without a composable orbit. The local reverse explicitly fills boundaries before composing across scales. |
| August: [three-face Helly defect](https://github.com/eliottcassidy2000/math/blob/75de9cb35e02255a76257af47e48761fa2683f4f/07-reflections/three-support-face-helly-defect-and-binary-origin-width-codex-20260803.md) | All pairwise witnesses need not yield a common third witness. The triangle cone is an actual jointly specified operator, not a claim that three pair selections are jointly consistent. |
| September: [carrier capacity after compression](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/07-reflections/2026-09-01-lrc14-witness-hypergraph-capacity-after-support-compression.md) | A compressed support can undercount simultaneous repairs. The direct split counts actual independent children modulo one explicit relation per parent. |
| October: [intransitivity and modular-tree fibers](https://github.com/eliottcassidy2000/math/blob/62430ddb33e685494ae50f00d05e24c837bb3e02/01-canon/theorems/THM-4803-intransitivity-is-the-relation-modulo-its-modular-tree-and-a000568-from-the-prime-cycle-index-census.md) | The cyclic-triple shadow leaves orientation choices inside modules. Those are exactly the kind of missing marks that can matter at even midpoint ties. |
| November: [joint ports and transport](https://github.com/eliottcassidy2000/math/blob/ab77b2c8aace02b8bf5632a4c65ad8c3627ed436/05-knowledge/results/joint_port_geometry_20261103/RECOVERY.md) | A surviving vertex need not have its old live port. Here the edge map, not just surviving vertices, determines the coarse circulation. |
| December: [intrinsic marked tournament slice](https://github.com/eliottcassidy2000/math/blob/75de9cb35e02255a76257af47e48761fa2683f4f/research/tournament_intrinsic_pivot_alexander_slice_20261213.md) and [integral tensor-overlap test](https://github.com/eliottcassidy2000/math/blob/b048c139a24fbc17470ff17bd009e47aedd28855/research/heraclitus-hypergraph-overlap-unipotent-tensor-smith.md) | A tournament can locate marks intrinsically, but the binary chain reverse still does not recover arithmetic coefficient transport or its torsion. |

The practical analogy is that a tournament is an **orientation register**, and a hypergraph is a **simultaneous-carrier register**. Neither replaces the chain map. In arithmetic, use the same three-way distinction: named overlaps, the actual coefficient maps, and the composition rule across refinements. That is a finite test for a shtuka candidate, not a recovery of the definition.

## Replay

The script tests triangle-grid factors 1–12, all eight edge tournaments, all compatible permutations (all six when the factor is odd), exact boundary identities, and exact recovery of each old cell.

```js
const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const pBits=[3,5,6], winner=(u,v,T)=>{const i=Math.min(u,v),j=Math.max(u,v),b=pBits.indexOf((1<<i)|(1<<j));return (T>>b&1)?j:i;};
const setPerm=(m,P)=>P.reduce((n,v,i)=>n^((m>>i&1)<<v),0);
const chainPerm=(c,P)=>{let a=0;for(let m=1;m<8;m++)if(c>>m&1)a^=1<<setPerm(m,P);return a;};
const d=c=>{let t=0;for(let m=1;m<8;m++)if(c>>m&1)for(let i=0;i<3;i++)if(m>>i&1)t^=1<<(m^(1<<i));return t;};
const cone=c=>{let t=0;for(let m=1;m<8;m++)if(c>>m&1)for(let i=0;i<3;i++)if(!(m>>i&1))t^=1<<(m|(1<<i));return t;};
let checked=0;
for(let k=1;k<=12;k++)for(let T=0;T<8;T++){
 let vs=[],V=new Map,fs=[],es=new Map();
 for(let i=0;i<=k;i++)for(let j=0;j+i<=k;j++){let q=[k-i-j,i,j];V.set(q.join(),vs.length);vs.push(q);}
 const at=(i,j)=>V.get([k-i-j,i,j].join()),edge=(i,j)=>i<j?i+"_"+j:j+"_"+i;
 for(let i=0;i<k;i++)for(let j=0;i+j<k;j++){fs.push([at(i,j),at(i+1,j),at(i,j+1)]);if(i+j+2<=k)fs.push([at(i+1,j),at(i,j+1),at(i+1,j+1)]);}
 for(const [i,j,l]of fs)for(const [v,w]of [[i,j],[j,l],[l,i]])es.set(edge(v,w),[v,w]);
 const supp=q=>q.reduce((s,x,i)=>s|(x?1<<i:0),0);
 const R=vs.map((q,i)=>{let w=supp(q);if(pc(w)===3)return 2+4+16;if(pc(w)===1)return 1<<w;let u=q.findIndex(x=>x),v=q.findLastIndex(x=>x);return 1<<(1<<(q[u]>q[v]?u:q[u]<q[v]?v:winner(u,v,T)));});
 const RI=new Map();for(const [name,[i,j]] of es){const b=R[i]^R[j],s=supp(vs[i])|supp(vs[j]),im=pc(s)===2?(b?1<<s:0):cone(b);if(d(im)!==b)throw Error("edge");RI.set(name,im);}
 let faces=0;const RT=(i,j,l)=>cone(RI.get(edge(i,j))^RI.get(edge(j,l))^RI.get(edge(l,i)));
 for(const [i,j,l]of fs){const b=RI.get(edge(i,j))^RI.get(edge(j,l))^RI.get(edge(l,i)),im=RT(i,j,l);if(d(im)!==b)throw Error("triangle");faces^=im;}
 if(faces!==(1<<7))throw Error("coarse face not recovered");
 for(const s of pBits){let sum=0;for(const [n,[i,j]]of es)if((supp(vs[i])|supp(vs[j]))===s)sum^=RI.get(n);if(sum!==(1<<s))throw Error("coarse edge not recovered");}
 for(const P of perms){if(k%2===0&&pBits.some((s)=>{const u=31-Math.clz32(s&-s),v=31-Math.clz32(s^(1<<u));return P[winner(u,v,T)]!==winner(P[u],P[v],T);}))continue;
 const F=vs.map(q=>{let v=Array(3);P.forEach((p,j)=>v[p]=q[j]);return V.get(v.join());});
 for(let i=0;i<vs.length;i++)if(R[F[i]]!==chainPerm(R[i],P))throw Error("vertex equivariance");
 for(const [n,[i,j]]of es)if(RI.get(edge(F[i],F[j]))!==chainPerm(RI.get(n),P))throw Error("edge equivariance");
 for(const [i,j,l]of fs)if(RT(F[i],F[j],F[l])!==chainPerm(RT(i,j,l),P))throw Error("face equivariance");
 checked++;
 }
}
console.log(checked,"factor/orientation/symmetry cases");
```
