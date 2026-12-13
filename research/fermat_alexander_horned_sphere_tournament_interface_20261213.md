# Alexander's horned sphere and the marked transitivity interface

[Alexander's 1924 construction](https://doi.org/10.1073/pnas.10.1.8) leaves an intrinsically ordinary 2-sphere, but its exterior is not simply connected. By [Alexander duality](https://pi.math.cornell.edu/~hatcher/AT/ATpage.html), each complementary component in S³ has the reduced homology of a point. Thus in this example ordinary homology of the regions misses what loops detect. Alexander's example depends on linked neighborhoods at arbitrarily small scales; the finite tournament construction below is a separation of invariants, not an embedding of the horned sphere or a model of its actual exterior group.

The repository's [marked refinement intervals](https://github.com/eliottcassidy2000/math/commit/d6cb37349d66e59db5942c44cffcb9c55d4da1fd) have the homotopy type of spheres or a point, and the [cyclic-triple hypergraph](https://github.com/eliottcassidy2000/math/commit/62430ddb33e685494ae50f00d05e24c837bb3e02) remembers far more than the number of triples. The construction here keeps another specifically marked piece of data: the *interface* between the two shores at a vertex. Its homotopy type is not subject to the refinement-interval classification.

## A two-shore link formula

For a tournament T, let Tr(T) be the simplicial complex of vertex sets inducing a transitive tournament. Equivalently these are the sets containing no directed triangle. Fix a named pivot v, an out-bank A (v→a) and an in-bank B (b→v), both nonempty. Take the induced tournaments on A and B transitive. Cross pairs b→a are **allowed**: such a pair and v are transitive. The opposite arrow a→b closes a directed triangle through v.

The link L=lk_v Tr(T) has as faces exactly the unions S∪U with S⊆A, U⊆B and all cross pairs allowed. Indeed, any such mixed face is ordered B then v then A; the individual banks are already ordered. Let D on A be the complex of subsets all of whose elements have a **common** allowed neighbor in B:

    D = union over b∈B of the simplex on {a∈A : b→a}.

Then **L is homotopy equivalent to the unreduced suspension of D** (if D has empty realization, L has two contractible components). To see this, cover L by the full A simplex and by the union of the closed stars of the vertices b∈B. Those stars and their intersections are contractible: the intersection for a nonempty U⊆B is the star of U, since all of B is a simplex and the cross-pair requirements combine. Hence the union of these stars is contractible by the nerve lemma. Its intersection with the A simplex is exactly D. The inclusions are subcomplex cofibrations, so replacing the two contractible terms by points in this homotopy pushout gives the suspension. This is the elementary two-bank instance of a [Dowker relation complex](https://arxiv.org/abs/2506.10909).

Conversely every nonempty finite simplicial complex K occurs **literally** as D: use its vertices as A and one b per facet, with allowed incidence precisely membership in that facet. Thus every suspension occurs as a pivot link. A finite decreasing filtration can be programmed by using one b per nonempty simplex present at the first stage, and clearing its entire allowed row when that simplex disappears. Clearing a row amounts only to reversals b→a into a→b. At specified checkpoints D is precisely the chosen complex. One may start from the transitive order B,v,A, where every cross pair is allowed, before trimming to the first desired stage. The monotone observable is the **pivot interface**; no monotonicity of global cycle count is claimed along those reversals.

## Two exact separations

1. **Same scores, different link.** Use four vertices on each shore. The allowed sets on A in B order are {0,1},{1,2},{2,3},{3,0} on the first board and {0,1},{0,1},{2,3},{2,3} on the second. The first D is a four-cycle, the second is two disjoint segments. The respective pivot links are S² and S¹ up to homotopy. Yet all labeled outdegrees agree (4,5,4,3,2,6,5,4,3) and both boards have 24 directed triangles. The old score-coordinate identity for the cyclic count, binom(n,3)−Σ binom(outdegree,2), explains why equal scores guarantee equal totals here. The replay separately builds both links and computes their mod-two Betti numbers.
2. **Contractible link, nontrivial interface group.** Take a finite simplicial model of the presentation complex with a,b and relators a³=(ab)² and b⁵=(ab)². Its cellular boundary in degree two has columns (1,−2), (−2,3), with determinant −1. Thus it is acyclic. Its fundamental group is nontrivial: a↦(123), b↦(13425) satisfy the relators, with ab=(25)(34), and give a nontrivial permutation image. The presentation complex has finite simplicial homotopy type (use simplicial mapping cylinders for the two attaching loops). Realize that model as D. The suspension is simply connected and acyclic, hence contractible by Hurewicz and Whitehead. A point interface also has contractible link, but trivial fundamental group. This is the finite analogue of the **loss of group information**, not a claim that Alexander's exterior group is the group of this example. A single two-shore full link has free fundamental group (rank one less than the number of components of nonempty D), so it cannot itself model a homologically trivial non-simply-connected exterior. The interface is the layer that can.

## The same interface at any limiting cyclic triangle density

Keep the original two banks and add a large tournament C on the A side. Direct v→C, every original a→C, and every C→b. No new vertex is allowed with a member of B, so D is unchanged. The A-side transitivity complex is still a cone: its first original vertex dominates the rest of A and the added bank. The same star-cover argument applies, since the B bank is still transitive and a mixed face still orders all its B vertices before the A ones. Thus the link is unchanged up to homotopy. Every triangle with two added vertices and one original vertex is transitive; only O(|C|) cycles are added outside C itself.

Given α∈[0,1/4], make C the ordered join of a regular odd-order tournament on an asymptotic fraction (4α)^(1/3) of its vertices and a transitive bank on the rest. Any regular odd-order tournament has directed triangle density tending to 1/4 by the score identity; no directed triangle straddles the two ordered blocks. The full tournament's cyclic triangle density therefore tends to α, with the prescribed D left intact. So even proximity to either end of the **density** spectrum says nothing about this marked topology. Density zero as a limit is not the same as a finite tournament being transitive.

The promising next step for Alexander's *actual* mechanism is to keep nested neighborhoods and the **maps** between their complement groups, not merely the homotopy types of the finite links. The monotone relation filtration above allows such questions to be asked on named data; it does not by itself establish wildness or a comparison with absolute shtukas.

## An induced tournament tower: even the full link maps forget the surviving loop

This combines the interface formula with the concurrent [strong-board realization of inclusions](https://github.com/eliottcassidy2000/math/commit/a29c0f41ccaf83a9f75ef96a82771272e5bebf83) and [commutator towers](https://github.com/eliottcassidy2000/math/commit/0412643749664a8a9d49134d7a4bc6e17bbc90da). The extra observation here is that the contrast survives even when one keeps the *homotopy classes of the complete pivot-link maps*, not merely their homology maps.

Let X_i be a wedge of 2^i circles. Use one system whose map sends each circle to the commutator of its two distinct children, and another with the constant maps. Their finite mapping telescopes K_i are nested finite complexes, with K_i homotopy equivalent to X_i and the inclusion corresponding to the chosen map. They may be taken simplicial: triangulate mapping cylinders of the loop maps with a collar between each explicitly subdivided source and the previous end. Alternatively use finite simplicial mapping cylinders of the relator circles to attach the relations “parent equals child commutator,” keeping the older finite complex as a subcomplex. The same construction with “parent equals the constant loop” handles the second system.

Encode each nested sequence by a literal growing two-bank tournament, not by declaring maps between unrelated boards. Put the vertices of K_i in A_i; introduce a permanent B marker for every simplex when it first appears and let its allowed neighbor set be exactly that simplex. New vertices of A have no allowed adjacency to an old marker whose simplex does not contain them. Keep the old internal bank orders; append new names at the end. Every old board is then induced, and both the interface inclusion and the full pivot-link inclusion are literal. In the link formula, the A simplices and B-star unions are natural contractible terms under restriction. Hence the map of link homotopy pushouts is the suspension of the interface inclusion. Each full link is a wedge of 2^i two-spheres, and in **both** systems each full-link inclusion is nullhomotopic: it induces the zero map on H₂, which decides any map from a wedge of two-spheres to a simply connected space by Hurewicz. Both infinite full links are therefore contractible (a map of a compact sphere into the simplicial union meets only a finite subcomplex, and contracts at a later stage).

In the constant system the interface limit has trivial fundamental group. In the commutator system every map on fundamental groups is injective: the distinct children occur in separate free factors, and each child commutator generates an infinite cyclic subgroup in its own free factor. The limit group is nontrivial and perfect, because each generator at any stage becomes a commutator at the next one. All reduced interface homology vanishes in both limits since stage homology is concentrated in degree one and all transition maps there are zero. Thus even the same full-link homotopy types **and null link maps** do not keep the nonabelian gluing. The marked interface maps do. Neither system is asserted to be the exterior of a spatially embedded sphere.

## Nine-vertex replay

```js
const C=[[0,1],[1,2],[2,3],[3,0]], D=[[0,1],[0,1],[2,3],[2,3]];
function check(R){
 const A=Array.from({length:9},()=>Array(9).fill(0));const arc=(i,j)=>{A[i][j]=1;};
 for(let i=0;i<4;i++){
  arc(0,1+i);arc(5+i,0);
  for(let j=i+1;j<4;j++){arc(1+i,1+j);arc(5+i,5+j);}
  for(let j=0;j<4;j++)if(R[j].includes(i))arc(5+j,1+i);else arc(1+i,5+j);
 }
 let ct=0,L=[];const add=(m,i)=>m>>i&1;
 for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)for(let k=j+1;k<9;k++)
  if(A[i][j]&&A[j][k]&&A[k][i]||A[j][i]&&A[k][j]&&A[i][k])ct++;
 for(let m=1;m<256;m++){let ok=true;for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(add(m,i)&&add(m,j+4)&&!R[j].includes(i))ok=false;if(ok)L.push(m);}
 const sets=Array.from({length:9},()=>[]);for(const m of L)sets[m.toString(2).replaceAll('0','').length].push(m);
 function rk(F){const piv=new Set;const basis=new Map;for(let x of F){while(x){const k=x.toString(2).length-1;if(piv.has(k))x^=basis.get(k);else{basis.set(k,x);piv.add(k);break;}}}return piv.size;}
 const ranks=sets.map((s,k)=>k<=1?0:rk(s.map(m=>sets[k-1].reduce((x,u,i)=>(u&m)===u?x|(1n<<BigInt(i)):x,0n))));
 const betti=sets.slice(1,-1).map((s,k)=>s.length-ranks[k+1]-ranks[k+2]);while(betti.at(-1)===0)betti.pop();
 return [A.map(r=>r.reduce((s,x)=>s+x,0)),ct,betti];
}
const x=check(C),y=check(D);
if(JSON.stringify(x.slice(0,2))!==JSON.stringify(y.slice(0,2))||x[1]!==24||x[2].join()!=='1,0,1'||y[2].join()!=='1,1')throw Error('separation');
console.log(x,y);
```
