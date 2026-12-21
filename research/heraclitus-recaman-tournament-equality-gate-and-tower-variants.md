# A tournament can test Recamán’s next move, not just record its history

Follow the [Recamán landing-gate archive](https://github.com/eliottcassidy2000/math/blob/7f3e9b741fd27643fc314184d2d99eff8f5409a7/05-knowledge/results/recaman_852655_landing_gates_20261201/README.md) and [Lagrange’s visited-set register](https://github.com/eliottcassidy2000/math/blob/379117ceaa893effd2216b93d1f94fd57324f40b/research/lagrange-automorphism-tower-recaman-tournament-membership-register-and-halting-variants.md). The older two expressions for 852655 (signed-walk landing and Hamiltonian-path count) preserved the integer, not the next branch. There is a different, exact bridge: build a tournament whose **automorphism group decides the membership test for that branch**, with no membership comparison used to construct its arcs.

## One plain-tournament equality gate

Take these two rigid strongly connected five-vertex tournaments, written as binary out-neighbor row masks:
```
R0=(16,1,3,7,14),   R1=(20,1,2,7,14).
```
They are nonisomorphic (or check all 120 relabelings). Encode a fixed-width binary word w as the ordered join T_w of its bit tournaments. The strongly connected components, in their canonical order, recover the whole word, and T_w is rigid. The encoded graphs all have the same vertex count.

Put T_x,T_y,T_y on the three vertices of a directed triangle: all cross-block arcs follow that triangle. Any module that meets two blocks meets all three, since a vertex in the untouched block sees the other two in opposite directions. A module meeting all three contains every vertex, because any omitted vertex in one block sees the other two in opposite directions. Consequently the three blocks are exactly the maximal proper modules. Every automorphism induces a rotation, and no within-block automorphism is available. The result is **C3 if x=y and 1 otherwise**. It computes equality as a symmetry without comparing x and y while constructing the arcs.

For a distinct visited set S and a nonnegative trial c, take the ordered join of these gates over y∈S. Each gate is strongly connected, so no automorphism can interchange the gate factors. The whole group is C3 iff c∈S and 1 otherwise. At the two visits to Recamán value 42, the first ensuing trial is 21 (already visited at index 9) and the second is 17 (unseen). The gate returns C3 and 1 respectively, yielding 63 and 17. At step 246755 the gate recognizes 359146 as old (its archived visit is 246751), so the algorithm takes the addition to 852656. A negative trial is handled separately by the sign rule, not encoded as a membership match.

With an edge-listed representation the gate can be built in time polynomial in the size of its vertex list; it uses 15 L |S| vertices at common bit width L. For state machines the same gate tests a binary counter against zero, with the increment/decrement and instruction update carried out by external prescribed rules. This gives a zero-test variant: tests use actual automorphisms of plain finite tournaments and the surrounding state is marked. It does **not** leave the state in the abstract output group. Indeed the output groups 1 and C3 have already forgotten x,y and S, and C3's ordinary Aut tower goes to C2 then to 1. Iterating that group alone does not run even a second machine instruction.

## A reverse-ray guard against cosmetic nonabelianity

A reverse Aut-ray with infinitely many nonabelian groups may still be only an abelian clock. Fix a complete perfect finite group P, for instance [M₁₁, whose outer automorphism group is trivial in the ATLAS](https://gaetan.chenevier.perso.math.cnrs.fr/ALG1/ATLAS.pdf#page=52). For every finite abelian A, the derived subgroup and center of P×A are exactly the two factors, so both are characteristic and Aut(P×A)=P×Aut(A). Therefore P×C_(2·3^j)→P×C_(2·3^(j−1)) is a reverse ray of nonabelian groups leading through P×C₂ to a complete terminal P. It uses no nonabelian coupling. If a fixed-terminal reformulation demands such a ray, require a genuinely interacting one (for example, directly indecomposable groups or a proof that no fixed complete direct factor can be discarded).

## Degree-size variant

If only vertex count matters, size-optimal rigid codes need asymptotically sqrt(2 log₂ M) vertices for M equipotent labels. For the upper bound, among n-vertex labeled tournaments all but o(1) are strong and rigid. A directed cut of size k costs k(n−k) prescribed arcs; union-bound over cuts. An automorphism has odd order (an involution would swap an arc). For a nontrivial permutation with support s and odd order, every unordered pair with at least one moved vertex lies in an orbit of size at least three, so invariance costs at least s(n−1)/3 binary choices. Union-bound over at most n^s candidates of each s≥3. Divide the resulting almost-full labeled count by n! and canonically enumerate the rigid strong types. The converse is the elementary labeled counting bound. This code is effective but unlike the five-vertex bit join is not a claim of fast construction.

## Conjecture variants to keep distinct

1. **Finite-table ordinary iteration** remains the target: a computable full multiplication table at time zero; no later register reset, extension operation, or choice of new shape. Separately specify canonical conjugation stabilization, repeated fixed isomorphism type, or eventual periodicity. Centerless finite seeds cannot encode both outcomes for canonical stabilization, by [Wielandt’s theorem as recalled by Hamkins](https://arxiv.org/abs/math/9808014).
2. **Intrinsic two-step register** is a smaller positive target: two freely readable numerical marks must survive an ordinary Aut block, while an intrinsic port branches on the first being zero. The equality gate gives a specification for the port, not its realization inside a group tower. The same spec admits cyclic-exponent and central-shear implementation attempts; test retention on both branches rather than just order.
3. **Fixed uncolored tournament with orbit reset** can implement a relative normalizer recursion, as in the companion construction. It permits a retained orbit partition; it strips the edge colors but not the infinite ambient object or the reset. A finite window only certifies a bounded-time claim.
4. **Worst-case finite tower time.** For any one decidable finite-stage stopping test P, let B_P(N) be the largest first-hit index among tables of order at most N that ever hit P, with empty maximum zero. It has exactly the Turing degree of the eventual-hit predicate: given B_P, iterate up to it; given a predicate oracle, enumerate the finitely many small tables, iterate the positive ones, and take the maximum. Proving no recursive bound would prove undecidability, but that alone would not establish the many-one halting compiler. This is specifically about a fixed stop test, rather than declaring nonhalt whenever one budget expires.

```js
const cores=[
 [16,1,3,7,14],
 [20,1,2,7,14]
];
const permutations=(L)=>L.length?L.flatMap((x,i)=>permutations(L.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]];
const win=(R,i,j)=>R[i]>>j&1;
const iso=(A,B,p)=>A.every((_,i)=>A.every((_,j)=>win(A,i,j)===win(B,p[i],p[j])));
const strong=R=>R.every((_,i)=>{let q=[i],s=new Set(q);for(let k=0;k<q.length;k++)for(let j=0;j<R.length;j++)if(win(R,q[k],j)&&!s.has(j)){s.add(j);q.push(j);}return q.length===R.length;});
const ps=permutations([0,1,2,3,4]);
if(!cores.every(R=>strong(R)&&ps.filter(p=>iso(R,R,p)).length===1)||ps.some(p=>iso(cores[0],cores[1],p)))throw Error("cores");
function rec(N){let a=[0],S=new Set(a),calls=[];for(let n=1;n<=N;n++){let c=a[n-1]-n,bad=c<0||S.has(c);let r=a[n-1]+(bad?n:-n);calls.push([n,c,bad]);a.push(r);S.add(r);}return {a,calls};}
const t=rec(246756);
if(t.a[20]!==42||t.a[21]!==63||t.a[24]!==42||t.a[25]!==17)throw Error("42");
if(t.a[246754]!==605901||t.a[246755]!==852656||t.a[246751]!==359146)throw Error("landing");

```
