# Finite end-extension sealing for matrix-unit algebras

Inspired by Alejandro Poveda, [The Failure of the Ultimate-L Conjecture](https://alejandropovedaruzafa.com/wp-content/uploads/2026/12/Arxiv.pdf), especially Lemma 2.6, Lemma 2.12 and Claim 2.17.2. The manuscript's main theorem derives Tower Sealing under its large-cardinal hypotheses; the present finite algebra theorem is an independent proof-method transfer, not a new proof of Poveda or an arithmetic construction of an absolute shtuka.

## What is transferable from the paper?

- Lemma 2.6 lifts a stronger projected elementary model by taking a hull, then proves its restriction is exactly the proposed smaller model; mixed Skolem terms falling in the smaller rank are represented by functions already in that rank.
- Lemma 2.12 finds a small covering set in an end-extension without admitting unintended old-rank data; the fine normal ultrafilter and critical point are essential to the infinite theorem.
- Lemma 2.17 gives an isomorphism from a local generic ultrapower to the externally presented transitive structure by showing the evaluation map is onto. In the full tower an order-type address recovers an arbitrary covered element; in the countable tower the proof instead codes the address into a stationary family. Both local and external generic fragments agree at the specified rank.
- Most important for our mathematics: local extension and final surjectivity are distinct proof obligations. The former is not a scalar rank estimate; it requires checking which mixed operations can return to an old chart.

Here we make the end-extension obligation exact in a discrete tournament/matrix carrier.

## Finite model and universal end-extension test

For a finite vertex set V and a reflexive transitive directed relation R, write A_R for the matrix-unit algebra span{E_xy : x R y} inside M_V(k), over any field k (or free coordinate algebra over any nonzero commutative base ring). Product E_xy E_yz=E_xz gives exactly transitive closure. Fix a partition P of V with blocks B_i; B is the full block-diagonal algebra.

A refinement of the internal register is an arbitrary disjoint union S of preorders S_i on B_i with R|B_i subset S_i. Say R is universally end-extensible for this partition if

    <A_R,A_S> intersect B = A_S

for every such internal refinement. This is the finite exact hull/restriction condition. It prevents a mixed word from generating any protected internal direction not already admitted by the refinement.

For each block i let F_{-i} consist of all ordered pairs inside the other blocks, and put

    C_i = TC(R union F_{-i}) restricted to B_i.

Then R is universally end-extensible iff C_i = R|B_i for every i.

Necessity: refine every other block to its full matrix algebra and leave block i unchanged. Any new pair in C_i violates the restriction.
Sufficiency: consider a path of R union S whose endpoints are in B_i. Split it at consecutive visits to B_i. A part wholly within B_i is in S_i. A part leaving and returning with no internal occurrence of B_i uses only R edges and arbitrary motion in other blocks, so its endpoints form an edge of C_i=R|B_i, hence of S_i. Composing in S_i proves the hull adds no protected internal direction.

Unlike checking pairwise overlap restrictions on the initial charts, this sees all products. An E_ij and E_jk product can return an E_ik that neither individual chart saw.

## One-shot least sealing envelope

Define

    Seal_P(R) = TC(R union C_1 union ... union C_h).

This is the unique least universally end-extensible preorder containing R. Indeed for each i, an added C_j arc with j != i is already permitted by F_{-i}; an added C_i arc expands into an R+F_{-i} path by definition. Hence Seal_P(R) is contained in TC(R union F_{-i}) and its restriction to B_i is exactly C_i. Adding F_{-i} again gives the same closure, proving universal end-extensibility by the test above. Conversely every sealed extension T contains C_i by necessity, so contains Seal_P(R). No iterative recomputation within a fixed partition is needed.

Consequently Seal_P is extensive, monotone and idempotent. All these statements reduce to coordinate inclusions and remain true after reduction modulo every prime. The cost dim(A_Seal/A_R) is exactly the number of added ordered pairs; over Z the coordinate quotient is free. This is an integral rank budget, NOT a bound on a general determinant or arithmetic height.

## Tournament specialization

Take R to be directed reachability of a tournament. Its strong components form a totally ordered condensation. Assign to each vertex its component position. Completing any other block bidirectionally merges the interval between its minimum and maximum component position. Overlapping intervals merge, because the forward total order already exists. For a target block i, C_i adds exactly the reverse directions between target vertices in an overlapping interval union of OTHER blocks. If n_{i,a} is the size of B_i's slice at component position a, its precise new internal cost on one such interval J is

    sum_(a<b in J) n_{i,a} n_{i,b}.

This follows because forward reachability was already present and each such ordered reverse pair is a new independent matrix unit. No arbitrary binary matrix labels were silently collapsed.

Four-vertex microcosm: transitive tournament 1<2<3<4, blocks {2,3} and {1,4}. Completing the outer pair permits the excursion 3→4→1→2 and adds precisely the single protected reverse direction E_32. Every individual initial chart misses that return. The exact sealing envelope adds precisely E_32 and restores universal lifting. This gives a literal finite instance of the user's mixed missing direction and of the ordered chart budget.

## Five-vertex noncommuting gluing and a common repair

A single partition seals in one step, but two different protected partitions need not commute. On the transitive tournament 1<2<3<4<5 take

    P={{1,2,4},{3,5}}, Q={{1,4,5},{2,3}}.

Seal_P alone changes nothing. Seal_Q merges 2,3. A subsequent Seal_P merges 2,3,4. Thus doing P then Q fails to achieve the common sealed object, while Q then P does. This is a genuine order-sensitive 4→5 phenomenon in this specified matrix-unit model, not an asserted equivalence to solvability of quintics or Mac Lane's pentagon.

For transitive tournaments of sizes 3,4 all ordered pairs of partitions commute (25 and 225 respectively); at size 5 exactly 32 of 2704 ordered pairs do not, at size 6 exactly 1600 of 41209. Exact recurrence below. For a finite family of partitions, any fair repeated sealing schedule eventually reaches the unique least common fixed point containing R: monotone extensiveness gives finite termination after at most |V|^2-|R| strict added directions, and every common fixed point dominates each step. This is the compatibility version of composing local repairs, without claiming that a coherence identity makes their costs vanish.

```js
function parts(n){let out=[];function rec(p,max){
 if(p.length===n){out.push(p);return}
 for(let j=0;j<=max+1;j++)rec([...p,j],Math.max(max,j))
}rec([],-1);return out}
function tc(R){let A=R.slice();for(let k=0;k<A.length;k++)
 for(let i=0;i<A.length;i++)if(A[i]>>k&1)A[i]|=A[k];return A}
function seal(R,P){let n=R.length,F=R.slice();
 for(let a of new Set(P)){
  let T=R.slice();for(let i=0;i<n;i++)for(let j=0;j<n;j++)
   if(P[i]===P[j]&&P[i]!==a)T[i]|=1<<j;
  T=tc(T);for(let i=0;i<n;i++)for(let j=0;j<n;j++)
   if(P[i]===a&&P[j]===a&&(T[i]>>j&1))F[i]|=1<<j
 }return tc(F)}
for(let n=3;n<=6;n++){
 let R=Array.from({length:n},(_,i)=>((1<<n)-1)^((1<<i)-1));
 let P=parts(n),bad=0;
 for(let p of P)for(let q of P)
  if(seal(seal(R,p),q).join()!=seal(seal(R,q),p).join())bad++;
 console.log(n,P.length,bad);
}
```

## Connections and next tests

This model puts the newly fused Hall-bank and the arithmetic chart effort into the same language: internal protection is exact reachability (not merely an overlap statistic), while the external choices can be consumed only after the protected return directions are admitted. For actual #151, maximal clique safety is still a separate nonlinear condition. For the absolute-shtuka effort, integral matrix-unit rank gluing is a finite proxy; a global object, real-valued dimensions, Frobenius compatibility beyond literal reduction and the product inequality remain separate missing arithmetic data. Poveda's use of supercompactness should not be replaced by ordinary finite compactness.
