# A symmetric reverse for the cycle register, and the tournament information it cannot keep

Griff Gurwell's *Golden Geodesic as a Spherical Computer* uses a binary circulation and its sheet-change bit on the projective icosahedral mesh. The [carried-chain midpoint obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/726c1e09f6776608d1c0e2746bed65c5b9216bb4/concepts/exact-vs-noisy-traces/golden-geodesic-coherent-refinement-and-midpoint-obstruction.md) is genuine: an even seam midpoint fixed by a swap cannot be sent to an invariant augmented vertex chain on its two exchanged endpoints. Nevertheless, after restricting the domain to **cycles** and giving a coarse edge access to its two incident parent faces, the full inherited icosahedral symmetry is available at *every* refinement factor. These two reverse maps have different types. The cycle reverse does not extend to an equivariant carried augmented chain map at an even factor.

## The correct register: antipodal face potentials

On the sphere above Q_f, pull a binary cycle up to the double cover. It is the boundary of a face-potential x, unique modulo the constant 1 (since H₁ of the sphere vanishes and the kernel of the face boundary is the sum of all faces). For each face F and its antipode F*, x(F*)=x(F)+h for a single bit h. Conversely every potential with this property descends to a cycle. Its bit h is zero exactly when x descends to an ordinary face chain, hence exactly for boundary cycles downstairs. This identifies h with the sheet-change bit without using a choice of vertex roots.

Subdivision repeats the value x(F) on all k² child faces of F. This is the usual subdivided cycle on edges: internal face boundaries cancel and an old edge gets its k segments. For the reverse, at the centroid of the old triangle take the three infinitesimal rays going toward its three corners. Each ray lies inside a unique fine triangle sufficiently close to the centroid, since no ray is parallel to an edge of the triangular grid. Read its potential and XOR the three reads, counting multiplicities. If 3 does not divide k, the three rays sample the same centroid-containing child and the XOR reads that child once. If 3 divides k, the centroid is a fine vertex and the three rays sample the three alternating triangles directed toward the corners. The rule commutes with **every permutation of the triangle vertices**.

The weight is odd, so adding a constant adds the same constant to its output; and the antipodal relation still has exactly the original h. On a copied face the output is its copied value. Thus this defines a full-symmetry linear cycle retraction. It is local on the *two-face patch* of each coarse edge: take the difference of the two output potentials, calculated in a common lift of those faces. Each difference of input potentials is the sum of fine edge bits along a dual path in that patch. Since the weights on each side sum to one, summing such differences gives the coarse edge value without knowing an absolute potential or querying outside the patch. This is not the seam-only, degree-zero locality of the midpoint obstruction.

The kernel has h=0. Choose a downstairs fine face potential and use its gauge to set all coarse outputs to zero. This leaves one independent linear constraint on the k² child coordinates of each of the 10f² old faces, so the detail kernel has dimension 10f²(k²−1). A deterministic refinement sequence retains these independent layers and the single sheet bit. For the 120→240→480 ladder the central child is unique and its centroid is the parent centroid, so forgetting the intermediate level gives the same reverse as two successive central selections. The same strict compatibility holds for products of factors prime to 3.

**What must be marked for arbitrary products.** No rule of stationary, carrierwise S₃-invariant odd face queries for factors 2 and 3 can commute with *both* 2-then-3 and 3-then-2 as maps on face potentials. Factor 2 has two odd banks (three corners or center); factor 3 has three size-three orbits and thus four odd banks. All eight pairs give different supports in the 36 children, by the exact integer replay below. This is not a claim against more general cycle retractions. The centroid ray rule gives a direct reverse at every frequency; to recover that same direct reverse after an arbitrary factorization, retain the original **three directed rays** and follow them into the correct descendants rather than recentering in a child. The final tiny triangles then depend only on the product frequency, not the subdivision order. Odd parity of the whole marked orbit lets the result descend without canonically ordering the rays.

## Tournament dictionary: the orientation register splits, but the cyclic-triple read need not commute

Replace an old vertex by a marked finite tournament module. A literal lexicographic blow-up copies a coarse arc to every pair across the two modules. Pick an odd orbit of each module's internal automorphism action and reduce any cross-module arc table by XOR on the product of the two selected orbits. This is invariant under the named internal automorphisms and commutes with swaps of the modules: a swap transposes the table and complements the arc bit, and odd weight complements the output exactly once. It retracts the copied orientation and is coherent on iterated marked blocks by taking products of the selectors. Every module has an odd orbit: a nonidentity involution of a tournament would swap some pair and reverse its arc, impossible; Cauchy's theorem then gives odd automorphism-group order. This elementary fact also appears in [the tournament automorphism literature](https://www.cambridge.org/core/journals/canadian-mathematical-bulletin/article/on-the-maximum-order-of-the-group-of-a-tournament/0F3F5F6F7B9EF46A26C088DF26214A71). In contrast, if an even module is replaced by an unstructured bag with full symmetric group, no invariant odd selector exists. Choosing an orbit can be made isomorphism-natural by using a canonical order on the finitely many vertex-rooted isomorphism types; no particular vertex of a cyclic triangle need be fixed.

For three marked odd sets A,B,C, write x_ab,y_bc,z_ca for the three cyclically oriented arc tables. The cyclic-triple bit is
     
    C(x,y,z) = 1+x+y+z+xy+yz+zx                 over F₂.

Compare XOR of all fine C's on A×B×C with C of the three coarse arc XORs. The constant and linear terms match. At the shared module B put u_b=Σ_a x_ab, v_b=Σ_c y_bc and X=Σ_b u_b, Y=Σ_b v_b. The xy discrepancy is exactly
     
    Σ_b u_b v_b + XY = ⟨u+X·1, v+Y·1⟩.

Add the analogous named contractions at A and C for the full discrepancy. This is zero on literal copied arcs, but generally nonzero on cross-edits that leave **every coarse arc** unchanged. Example: let |A|=|C|=1, |B|=3, u=(1,1,0), v=(1,0,1), z=0; the coarse triple is cyclic but all three fine triples are transitive. Replacing u and v by zero leaves all coarse arcs unchanged and gives an odd fine cycle count. The tensor nature is literal: the shared vertex index must be contracted before forgetting it.

The two centered vectors at B lie in the even-sum space of dimension |B|−1. Its dot product is nondegenerate, since the perpendicular to that space is the all-ones line and |B| is odd. Hence any fixed linear summary of one centered vector that must answer the discrepancy for **every** other centered input needs exactly |B|−1 bits. This is a sharp one-interface bound, not a claim that arbitrary systems require adding all interface costs. It explains why exact orientation recursion does not automatically yield exact cyclic-hypergraph recursion.

## Archive trail: what to reuse and what not to identify

These are independent archive sources. Dates below are their session dates or directory dates; an exploratory note is not a theorem.

| Session or collection | Transfer to the new model |
|---|---|
| [March: 3-uniform hypergraph census](https://github.com/eliottcassidy2000/math/blob/8c33d8d9df1f5629767ef4dbc23d0d58fb629c40/04-computation/b_3uniform_v2.txt) | Arbitrary ternary incidence is a separate carrier from a tournament; subset generation is not realizability. |
| [April 17: transitive faces and cyclic triples](https://github.com/eliottcassidy2000/math/blob/ab77b2c8aace02b8bf5632a4c65ad8c3627ed436/01-canon/theorems/THM-290-beta1-beta3-seesaw-proof.md) | The transitive-face complex forbids directed cycles of length three. Use that elementary identity, not this note's unfinished path-homology program. |
| [May 31, S430: labeled incidence core](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/05-knowledge/hypotheses/HYP-1900-lrc-tournament-incidence-core.md) | Keep incidence owners while passing between forms of runner obstructions; “leafless” protection was a program, not a theorem transferred here. |
| [June 26, S206: LRC lens map and constraint-state fibration](https://github.com/eliottcassidy2000/math/blob/ab77b2c8aace02b8bf5632a4c65ad8c3627ed436/00-navigation/LRC-LENS-MAP.md) | Lifting a coarse feature into admissible finely labeled states is a different step from recognizing its geometric shape. |
| [July 14: minimal blocker complexes and Čech labels](https://github.com/eliottcassidy2000/math/blob/ab77b2c8aace02b8bf5632a4c65ad8c3627ed436/00-navigation/LRC14-FRONTIER-AND-AVENUES-2026-07-14.md#research-avenues) | Pair intersections alone do not identify a forbidden triple; names and endpoint constraints are part of the test. |
| [July 17: formalization manifest](https://github.com/eliottcassidy2000/math/blob/ab77b2c8aace02b8bf5632a4c65ad8c3627ed436/00-navigation/LRC14-FORMALIZATION-MANIFEST-2026-07-17.md) | Runner–signed-card–modulus has three types of addresses. A tournament orienting one type cannot store the whole handoff. |
| [August 15: atomized sheet covers and cochains](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/01-canon/theorems/THM-3402-atomized-sheet-covers-and-constructive-cochain-locus.md) | Keep individual atom footprints before replacing them by owner or coverage summaries. |
| [September 1: endpoint-595 residual compression](https://github.com/eliottcassidy2000/math/blob/f9d08f0980049bf06e1072c6ad3ccee5a5265197/01-canon/theorems/THM-4307-lrc14-endpoint-595-support-threshold-residual-hypergraph-compression.md) | Compression is backed by a marked support/failure test on that finite instance, not a general disappearance of interactions. |
| [October 26: C₃ modular-tree fiber](https://github.com/eliottcassidy2000/math/blob/62430ddb33e685494ae50f00d05e24c837bb3e02/01-canon/theorems/THM-4803-intransitivity-is-the-relation-modulo-its-modular-tree-and-a000568-from-the-prime-cycle-index-census.md) | The archive's unsigned triple deck loses prime flips and linear-node order. A retraction for actual orientations cannot be read off from this deck. |
| [October 26, Session 67: information and intransitivity recovery](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/05-knowledge/results/session67_metagraph_enumeration_information_20261026/session67-information/INFORMATION_INTRANSITIVITY_RECOVERY.md) | Keep signed curl and named overlap rather than assuming that score or unsigned recovery preserves the next move. Includes pointers back to March information work. |
| [November 11: five-core incidence and history](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/05-knowledge/results/five_core_web_20261111/history/INCIDENCE_AND_HISTORY.md) | Model compatibility on literal arc hyperedges; a projection onto pairwise conflicts can forget the common core. |
| [November 11, Session 252: fivefold historical atlas](https://github.com/eliottcassidy2000/math/blob/b6f5132fef41f37535a65d4ff2c69369eccf72f8/05-knowledge/results/session252_fivefold_bridges_20261111/HISTORICAL_ATLAS.md) | Parity extraction can separate signed and unsigned parts; it does not identify path and conflict polynomials. |
| [December 3: Petersen golden seam traces](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/05-knowledge/results/petersen_golden_seams_20261203/TRACES.md) | Trace counts can miss the named affine transport even when they distinguish several return orders. |
| [December 14: oriented-block refinement of C₃ fibers](https://github.com/eliottcassidy2000/math/blob/d1060649fc18cde951d480c5a8f62e1e398fdda3/research/tournament_c3_block_fiber_shuffle_and_queries_20261214.md) | Supplying within-block orientations constrains the legal cross-arc fiber; the mixed-edit counterexample above is about arbitrary cross tables, not a claim that all legal fibers are arbitrary arrays. |
| [December 17: rank-two congruence nerves](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1f7ae5fa72071a25f93715cdca4dc5d0d6c64e01/research/congruence-nerve-realization-and-marked-join-defect.md) | The same overlap nerve can realize a first failure at a chosen digit; it does not by itself bound the marked integral join. |

The common usable rule is to treat orientation, global cycle class, and shared-index contractions as different outputs. A map can be a perfect reverse for the first two and still discard the mixed term of the third. This is a finite refinement and tensor dictionary, not the missing absolute-shtuka construction.

## Exact replay

```js
const triples=n=>{let R=[];for(let a=0;a<=n;a++)for(let b=0;b<=n-a;b++)R.push([a,b,n-a-b]);return R;};
function T(k){return [1,-1].flatMap(s=>triples(k-(s===1?1:2)).map(a=>({a,s}))); }
const type=({a,s})=>[s,...a.slice().sort((x,y)=>x-y)].join(",");
const key=({a,s})=>[s,...a].join(",");
function keyVerts({a,s}){return [0,1,2].map(i=>a.map((x,j)=>x+(s===1?+(i===j):+(i!==j))).join(",")).sort().join(";");}
function nest(k,S,l,U){
 return S.flatMap(x=>{
 const V=keyVerts(x).split(";").map(y=>y.split(",").map(Number));
 return U.map(y=>keyVerts(y).split(";").map(z=>z.split(",").map(Number).reduce((R,w,j)=>R.map((a,i)=>a+w*V[j][i]),[0,0,0]).join(",")).sort().join(";"));
 }).sort().join("|");
}
function banks(k){
 const X=T(k),types=[...new Set(X.map(type))];
 return Array.from({length:1<<types.length},(_,i)=>X.filter(x=>i>>types.indexOf(type(x))&1)).filter(x=>x.length%2===1);
}
function sel(k){
 return T(k).filter(({a,s})=>{
  if(k%3===1)return s===1&&a.every(x=>x===(k-1)/3);
  if(k%3===2)return s===-1&&a.every(x=>x===(k-2)/3);
  return s===-1&&a.slice().sort((x,y)=>x-y).join()=== [k/3-1,k/3-1,k/3].join();
 });
}
for(let k=1;k<=22;k++)for(let l=1;l<=22;l++){
 if(sel(k).length!==(k%3?1:3))throw Error("selector");
 if(k%3&&l%3&&nest(k,sel(k),l,sel(l))!==sel(k*l).map(keyVerts).sort().join("|"))throw Error("composition");
}
if(banks(2).length!==2||banks(3).length!==4)throw Error("orbits");
for(const x of banks(2))for(const y of banks(3))
 if(nest(2,x,3,y)===nest(3,y,2,x))throw Error("unexpected commutation");
const xor=xs=>xs.reduce((a,b)=>a^b,0), cyc=(x,y,z)=>+(x===y&&y===z);
const u=[1,1,0],v=[1,0,1];
if(cyc(xor(u),xor(v),0)!==1||xor(u.map((a,j)=>cyc(a,v[j],0)))!==0)throw Error("counterexample");
for(let a=0;a<128;a++)for(let b=0;b<128;b++){
 const U=Array.from({length:7},(_,i)=>a>>i&1),V=Array.from({length:7},(_,i)=>b>>i&1);
 const x=xor(U),y=xor(V);
 if((xor(U.map((t,i)=>t&V[i]))^(x&y))!==xor(U.map((t,i)=>(t^x)&(V[i]^y))))throw Error("centered contraction");
}

```
