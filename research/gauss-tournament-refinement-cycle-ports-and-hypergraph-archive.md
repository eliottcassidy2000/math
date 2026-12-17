# Tournament refinement: exact cycle recovery and the surviving port modes

The spherical count in the prompt is that of a triangulated sphere: the cycle rank of its 1-skeleton is F−1, by Euler, so the old-to-new gain is exactly the change in face count. In a tournament blow-up the 1-skeleton is complete, and the old-to-new gain is different. The genuine common structure is a split binary chain map, together with a distinction between graph cycles, filled faces, and the marked sheet observable.

## 1. Lift, refine and reverse on actual tournament modules

Let T have n vertices and replace vertex i by a nonempty tournament module B_i of size k_i. Every edge between B_i and B_j has the coarse direction i→j or j→i. Work with F₂-chains. Let P send vertices to their module, cross edges to the corresponding old edges, and internal edges to zero. It commutes with boundary. Pick a binary vector s_i supported on B_i whose coefficient sum is one. Lift i to s_i and ij to s_i⊗s_j (all selected cross edges). This is a chain map because the augmentation of each s_i is one, and P composed with the lift is exactly the identity. Thus the old cycle and the new detail are kept independently, and sum to the observed fine cycle.

For a uniform k the independent graph detail is
```
binom(nk−1,2) − binom(n−1,2).
```
A coarse sheet-change bit, represented by a linear functional on the coarse cycle space, pulls back by P, so it survives every refinement. A *separately specified* fine sheet parity need not agree: it agrees for every fine cycle exactly when it vanishes on ker P and its lift-restriction matches the named old functional. This test keeps the voltage mark rather than assuming it from the count. When both sheet reads are defined only on homology, use the induced P on homology instead.

## 2. Odd/even: name which group and which sort of reverse

For a group permuting modules and ports, an equivariant **local chain section** exists iff each coarse-vertex stabilizer has an odd orbit on its fiber. Indeed an invariant vertex chain is constant on the orbits; augmentation one is possible precisely under that criterion. Select a stabilizer-invariant s_i for orbit representatives; transport it to other modules and use the tensor formula. It also lifts every marked face to s_i⊗s_j⊗s_l.

For any finite group of odd order the condition holds for all module sizes. Equivalently sum the conjugates of any chain section over the group: over F₂ the odd sum still has P composed with it equal to the identity. This includes a fivefold action and, more strongly, **every group of genuine tournament automorphisms that preserves the refinement map**. A nontrivial involution cannot be a tournament automorphism: a transposition in its permutation cycles would reverse the unique arc between that pair. Hence a finite tournament's automorphism group has odd order. Even k is not itself an obstruction in directed tournaments. The obstruction returns when the symmetry requirement includes converse or independent unsigned port permutations. With a transitive even stabilizer no local vertex section exists; if ports can be permuted independently and transitively in every even block, any invariant fine *graph cycle* has zero coarse image (its cross-edge coefficients are constant on even-sized cross-edge orbits).

Do not confuse that stronger independent symmetry with one global converse. For example take the coarse directed triangle A→B→C→A and double each vertex by a transitive pair numbered 0,1. The converse involution swaps A_j with B_(1−j) and C_0 with C_1. There is no invariant local lift of vertex C. But the binary cycle A_0–B_1–C_0–C_1–A_0 is invariant and projects to the old triangle. No invariant triangle can do that, since its sole C-vertex would have to be fixed. Thus a single swapped seam can be absorbed by one extra edge at the **cycle** level, but not by a local vertex reverse. It is an undirected binary chain, not a claim about a directed four-cycle.

## 3. What the actual cyclic-triple hypergraph does to the detail

Choose any marked coarse cyclic triangles to fill. In the fine complex fill all cross-module triples over each such marked triangle and any specified cyclic triangles inside each B_i. There are no cyclic triangles using exactly two modules, since the external vertex sees the two internal vertices in the same direction. Call the coarse and internal complexes X and X_i. Put W_i=ker(augmentation on the vertex coordinates of B_i), of dimension k_i−1. Let L_i be the marked link graph on **all the other coarse vertices**, with edge jl if ijl is a marked face (count isolated ports). Say a coarse edge is bare if it has no marked triangle. Then the exact splitting is
```
H1(fine;F2) = H1(X;F2)
  ⊕ (⊕_i H1(X_i;F2))
  ⊕ (⊕_{bare ij} W_i⊗W_j)
  ⊕ (⊕_i W_i⊗F2^{π0(L_i)}).
```
It is natural for chosen equivariant s_i, but no canonical selection in a forbidden symmetry is asserted.

Proof: split the vertex space of each module as ⟨s_i⟩⊕W_i. The cross-edge tensor consists of one old edge, two one-sided port modes, and the two-sided rectangle mode W_i⊗W_j. A one-sided port w_i⊗s_j has boundary w_i; correct it inside module i by the binary edge chain s_i∧w_i, whose boundary is w_i. This yields a port cycle for each neighbor j. Internal cycles and the cross-edge coordinates prove independence. In a lifted filled face, expand its three tensor factors in the same splitting. Zero W-factors give the old triangle. One W-factor at i identifies exactly ports j and l for that w_i. Two W-factors kill exactly the W_i⊗W_j rectangle. Three W-factors have zero boundary. Internal faces impose exactly the internal relations. Counting link components therefore gives the final port term.

For a coarse directed triangle and transitive replacement modules, the 6-vertex blow-up adds nine graph-cycle bits, but filling all cross triangles leaves only three homology bits, one per coarse vertex. At k=3 the corresponding counts are 27 and six. If the coarse tournament is doubly regular and every cyclic face is marked, each coarse edge lies in a face and every link is connected: its two shores are in- and out-neighbors, each of size (n−1)/2, with link degree (n+1)/4, strictly more than half a shore. Consequently exactly Σ_i(k_i−1) port bits survive besides the old and internal homology. Unlike graph-cycle rank, this answer uses the actual hypergraph, not just the number of newly copied vertices.

## Archive trail and how to reuse it

The early enumeration work keeps connected components separate from counts; the summer collision and blocker papers keep simultaneous constraints separate from a union of allowed pair events. The autumn modular-tree and Sierpiński work justify analyzing one actual module blow-up at a time. The winter voltage and Witt examples tell us which observables and comparison maps to retain after contracting the module. In the present theorem those three distinctions become, respectively, the link component spaces, the marked face operations, and the sheet functional.

- [March 8: connected uniform hypergraphs (Euler transform)](https://github.com/eliottcassidy2000/math/commit/b7d648bc10d6f4d5172a15f033797a18747524fc)
- [March 9: uniform hypergraph census across ranks](https://github.com/eliottcassidy2000/math/commit/d9ff82a13b2843ca4ec9b125a16ede40b82d459a)
- [March 22: size-five spherical metagraph is not the icosahedron](https://github.com/eliottcassidy2000/math/commit/0c3199d54e007a1673e7847a378416eb71f95400)
- [April 3: metagraph, cycle covers and purity](https://github.com/eliottcassidy2000/math/commit/ca38e476380f790c585c83a55550197cb7168705)
- [May 30: endpoint collision hypergraph](https://github.com/eliottcassidy2000/math/commit/0bef8c6c6ebeb96d57cea6cc6145baa3b8aa87ca)
- [June 2: named clock obligations as hyperedges](https://github.com/eliottcassidy2000/math/commit/70e7729f4082c794a282d2169e4a73c8bcee1c48)
- [July 1: cyclic-triangle link designs](https://github.com/eliottcassidy2000/math/commit/25499c447d4414779c8a55daf07b85430b903eae)
- [July 16: even covers as a cycle-space filtration](https://github.com/eliottcassidy2000/math/commit/f9870965f45cc8d1ba386331a331f6fc47e60446)
- [July 25: simultaneous blocker handoff](https://github.com/eliottcassidy2000/math/commit/85a30e68a5fa7f5f91990ac1d2e05de1492ff5bf)
- [August 27: response hypergraph frontier](https://github.com/eliottcassidy2000/math/commit/b374f1e6bb85525fd077dd59488461d6ab429919)
- [September 1: residual-hypergraph compression](https://github.com/eliottcassidy2000/math/commit/f9d08f0980049bf06e1072c6ad3ccee5a5265197)
- [October 21: r-uniform Camion interpolation scale](https://github.com/eliottcassidy2000/math/commit/be53c09bdd7c5fb3778279008cbbd5b3f19c2e45)
- [October 22: ternary Sierpiński tournament blow-up](https://github.com/eliottcassidy2000/math/commit/26967fe4cb106d34c489cc5279c11103d1080739)
- [October 26: cyclic-triple hypergraph and modular-tree fibers](https://github.com/eliottcassidy2000/math/commit/62430ddb33e685494ae50f00d05e24c837bb3e02)
- [October 28: audit of truncated hypergraph composition](https://github.com/eliottcassidy2000/math/commit/f56c1d399d6b365ca5bba0e702a46406b49d5e1b)
- [November 13: historical clock and uniform-hypergraph transfer](https://github.com/eliottcassidy2000/math/commit/0360192113ba3d05ef04d95b909136797177fad3)
- [December 10: hemi-icosahedron voltage two-graph](https://github.com/eliottcassidy2000/math/commit/f0fe30f4505a5396a9fb69574d231dd6897c82e9)
- [December 10: partial Witt graph–hypergraph threshold](https://github.com/eliottcassidy2000/math/commit/d270d4314616dadfd5c8f8975d65f20b828f4073)
- [December 11: elliptic moving palettes realize arbitrary hypergraph covers](https://github.com/eliottcassidy2000/math/commit/2d009221c70a07885111cc90bafa5a286292f05d)
- [December 15: coefficient-safe mark sharing by hypergraph coloring](https://github.com/eliottcassidy2000/math/commit/85dfbfb90e54979946224d23822a6fcec43bafa4)
- [December 16: cleanup hypergraphs from first and second jets](https://github.com/eliottcassidy2000/math/commit/d2d8d44d789eb361550164f1aa1dfae007119578)
- [December 17: same Gram, different torsion on actual cyclic triples](https://github.com/eliottcassidy2000/math/commit/9b552d3956dfd7fe1d575d582d75786c5fc83663)

## Exact finite check of the hypergraph formula

The replay tests arbitrary marked 3-faces, a stronger combinatorial test than choosing only cyclic triples of a tournament. The proof specializes to those directed marks, and only in that specialization is the two-module prohibition automatic.

```js
const pairs=n=>{const o=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)o.push([i,j]);return o};
const ts=n=>{const o=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)o.push([i,j,k]);return o};
function betti(n,F){
 const E=new Map(pairs(n).map((e,j)=>[e.join(),1n<<BigInt(j)])), B=new Map;
 for(const [i,j,k] of F){
  let x=E.get([i,j].join())^E.get([j,k].join())^E.get([i,k].join());
  while(x){let y=x&-x;if(!B.has(y)){B.set(y,x);break}x^=B.get(y);}
 }
 return (n-1)*(n-2)/2-B.size;
}
function comps(n,i,F){
 const D=Array.from({length:n},(_,j)=>j),f=j=>{while(D[j]!==j)j=D[j];return j};
 for(const t of F)if(t.includes(i)){const [a,b]=t.filter(j=>j!==i);D[f(a)]=f(b)}
 return new Set(D.map((_,j)=>f(j)).filter((_,j)=>j!==i)).size;
}
let checked=0,seed=38387;const bit=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed&1};
for(let n=3;n<=6;n++)for(let h=0;h<50;h++){
 const F=ts(n).filter(bit),k=2+h%3;
 const I=Array.from({length:n*k},(_,i)=>i),K=[];
 for(const [a,b,c] of F)for(let x=0;x<k;x++)for(let y=0;y<k;y++)for(let z=0;z<k;z++)K.push([a*k+x,b*k+y,c*k+z]);
 const inner=Array.from({length:n},()=>ts(k).filter(bit));
 for(let i=0;i<n;i++)for(const t of inner[i])K.push(t.map(x=>i*k+x));
 const bridge=pairs(n).filter(e=>!F.some(t=>e.every(i=>t.includes(i)))).length;
 const want=betti(n,F)+inner.reduce((s,T)=>s+betti(k,T),0)+bridge*(k-1)**2+Array.from({length:n},(_,i)=>comps(n,i,F)).reduce((a,b)=>a+b,0)*(k-1);
 if(betti(I.length,K)!==want)throw Error([n,k,h,want]);
 checked++;
}
if(checked!==200)throw Error(checked);
```
