# Alexander's sphere separates tournament spectrum from complement holonomy

A wild sphere and a tame sphere can carry **exactly the same coherent, fully labeled tournament tower**. This remains true at any chosen limiting cyclic-triangle density, or with any one exactly attainable Hamiltonian-path count held fixed through the tower. The difference appears in an extra, ambient reading: the classical horned exterior has a nontrivial five-sheet monodromy and a regular 60-sheet monodromy, but **no** nontrivial monodromy preserving a fixed tournament on a finite fiber.

These are separation and construction results. They do not classify the Hamiltonian-path count spectrum, and the abstract tournament arcs are marks on labeled vertices, not a claim that a complete graph embeds in the sphere's triangulation.

## 1. The intrinsic mark can be kept identical

Use a common abstract S² with nested finite triangulations of mesh tending to zero. Mark it by a tournament on its countable vertex union, then transport the same labels and orientations through the ordinary embedding and through [Alexander's horned embedding](https://doi.org/10.1073/pnas.10.1.8). The face orientations are restrictions to actual triangular faces; the complete tournament also specifies arcs between vertices that are not neighbors in the mesh. At every stage the marked triangulations are isomorphic, not merely equal in some statistics. Any intrinsic computation on the marked complexes therefore agrees, including directed triangle counts, Hamiltonian-path counts, and the face costs and parity registers from the [surface postman work](https://github.com/eliottcassidy2000/math/blob/34a7589a8baca691b5aab8032bc287e3b648bda1/research/cyclic_pages_sheared_torus_lattice_coset_20261213.md).

**Hamiltonian-path spectrum.** Take any finite seed tournament T realizing H(T)=h in the sense of the [spectrum archive](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session136_full_tournament_spectrum_20261102/README.md). Put its vertices in the first sufficiently large mesh, direct every cross-arc from the seed to the rest, and order the rest transitively. Every Hamiltonian path must use the whole seed first and the ordered tail second, so H=h at every further refinement. Thus every attainable h, including h=1, admits both ambient readings. This makes no claim about unattained h.

**Cyclicity spectrum.** For any c in [0,1/4], put θ=(4c)^(1/3). Enumerate vertices in insertion order and declare vertex j active when floor(θj)>floor(θ(j−1)). All active vertices beat all inactive ones, which are transitive. Within the active vertices, number them in order; for i<j direct i→j exactly when j−i is odd. In the first M active vertices every outdegree is M/2+O(1), since at each vertex the qualifying distances alternate on both sides. The identity C₃=binom(M,3)−Σ_v binom(d⁺(v),2) gives C₃=M³/24+O(M²). Mixed triples are transitive and M=floor(θn), so the cyclic-triangle density tends to c. The limiting upper bound 1/4 follows from the same identity and convexity. If we are free to refine rapidly, even an arbitrary stage-by-stage density profile in this interval can be tracked with error tending to zero: put a new block after the old vertices in a transitive sum, prescribe the new block's density, and take its size arbitrarily large compared with the old part. All old arc labels persist.

## 2. A metric test that really uses the embedding

Fix a loop γ in the exterior and define the clearance R_S(γ) of a compact sphere S to be the supremum, over all continuous disk maps F with boundary γ in ambient R³, of min over z∈D² of dist(F(z),S). Crossing S is allowed in the optimization and gives zero clearance. A disk avoiding S stays in the same component as γ and has positive clearance by compactness. Thus R_S(γ)>0 exactly when γ contracts in the exterior.

For any two nonempty compact obstacles S,S', their distance functions differ pointwise by at most d_H(S,S'). Taking first the disk minimum and then the supremum over the **same disk maps** proves

    |R_S(γ)−R_S'(γ)| ≤ d_H(S,S').

For a noncontractible loop in the horned exterior, R_S=0. Let S_j be the tame finite-stage spheres of the classical construction converging to S in Hausdorff distance. For all large j the same loop is outside S_j: a compact path from its basepoint to a point beyond all spheres stays a positive distance from S, as does the loop. The tame exterior is simply connected, so 0<R_{S_j}(γ)≤d_H(S_j,S). In other words, even though every finite-stage exterior permits a disk, no sequence of fillings has a uniformly positive margin. On a tame comparison sphere placed away from a fixed ambient disk filling γ the margin is positive. This is an ambient variable the tournament marks do not determine.

## 3. The sharp five-sheet read and why tournament-valued transport misses it

Use [Hatcher's explicit exterior exhaustion](https://pi.math.cornell.edu/~hatcher/AT/AT-doublepage.pdf#page=90) for the classical Alexander horned sphere. Its exterior group G is a direct limit of free groups on the binary level sets: each parent generator maps to the commutator of its two children. This exhaustion uses the complements of the nested handle neighborhoods, **not** the simply connected exteriors of the tame S_j in the clearance argument. The bonding maps are injective, and the root loop is nontrivial. Every generator becomes a commutator, so G is perfect. The same vanishing of first homology follows by [Alexander duality](https://pi.math.cornell.edu/~hatcher/AT/AT-doublepage.pdf#page=132); it does not imply simple connectivity.

Every element of the 60-element alternating group A₅ is a commutator, as checked by the finite replay below. Send the root to a 5-cycle and recursively choose two commutator factors for each parent. Each level is free on its generators and the assignments agree with the bonding maps, so they give one map G→A₅. The standard action on five letters is transitive already under that root cycle. Hence it gives a connected five-sheet cover of the exterior and the root loop permutes all five sheets cyclically. Conversely any action on at most four letters has solvable image since S₄ is solvable; a perfect group has no nontrivial solvable image. Thus five sheets are minimal among connected nontrivial covers. No tame exterior admits such a connected cover.

The regular action of the image gives a 60-sheet cover, because the image is a nontrivial perfect subgroup of A₅. In fact every group of order below 60 is solvable: by [Burnside's two-prime theorem](https://www2.math.upenn.edu/~chai/notes_clc_courses/course_notes_ugrad/burnside_pq_v3.pdf), a nonabelian simple factor below 60 could only have order 30 or 42; order 42 has a normal Sylow 7 subgroup, and at order 30 the 6 Sylow 5 and 10 Sylow 3 subgroups required by simplicity already force 44 nonidentity elements. Apply this to composition factors. It follows also that 60 is the minimum size of a nontrivial finite **regular** sheet group here.

**Tournament restriction.** If every monodromy map must preserve one fixed tournament on the finite sheets, its image lies in that tournament's automorphism group. This group has no involution, because an involution swaps some pair and would reverse that pair's arc. So it has odd order and is solvable by [Feit–Thompson](https://msp.org/pjm/1963/13-3/pjm-v13-n3-p.pdf#page=3). Thus every such action of G is trivial, no matter how many sheets or how transitive their tournament is. In the earlier surface-page model, binary parity correctly measured an intrinsic homology obstruction. Here the exterior requires a non-solvable action, and imposing one globally fixed tournament on the states erases it. Local charts or transport that does not preserve one fixed fiber tournament are not excluded.

### Replay of the finite group step

Permutations use images of 0,1,2,3,4, with products composed right to left. The output is one pair of commutator factors for the 5-cycle with images 1,2,3,4,0.

```js
const A=[];
for(let i=0;i<120;i++){
 let n=i, pool=[0,1,2,3,4], p=[];
 for(let k=5;k>0;k--){p.push(pool.splice(n%k,1)[0]);n=Math.floor(n/k);}
 let inv=0;
 for(let j=0;j<5;j++)for(let k=j+1;k<5;k++) inv+=+(p[j]>p[k]);
 if(!(inv&1))A.push(p);
}
const mul=(p,q)=>q.map(v=>p[v]);
const inverse=p=>p.map((_,v)=>p.indexOf(v));
const comm=(p,q)=>mul(mul(mul(p,q),inverse(p)),inverse(q));
const D=new Map();
for(const p of A)for(const q of A)D.set(comm(p,q).join(''),[p,q]);
if(A.length!==60||D.size!==60||A.some(p=>!D.has(p.join(''))))throw Error('A5');
console.log(D.get('12340'));
```
