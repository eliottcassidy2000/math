# The 1,1,1,5 tiling fiber, and what survives contraction

Start with [Nemenyi’s fixed-Hamilton-path tiles](https://github.com/eliottcassidy2000/math/blob/dbb31b6cb145310355dc126e2c695b99e7844b1f/05-knowledge/results/rule30_intrinsic_odd_tournament_tower_eight_tiles_20261211.md), the [graceful/square-sum exchange notebook](https://github.com/eliottcassidy2000/math/blob/0f7d0c14a6d8e067d75edef5e9cad3ef6a4546f2/04-computation/experiments/graceful_square_exchange_20261019.py), and the [prefix/parity/endpoint square-sum recursion](https://github.com/eliottcassidy2000/math/blob/0f7d0c14a6d8e067d75edef5e9cad3ef6a4546f2/01-canon/theorems/THM-4850-ninja-pairs-of-the-square-sum-graph-start-at-42-and-the-base-49-numeration.md). These are three different state spaces. Keeping track of the exact marked seam, rather than only the unrooted shape, gives a comparison on all orders and a sharp difference at order 118.

## The five is a 4-cycle’s four cuts plus one open path

Fix a standard directed spanning word 1→2→⋯→n and leave the other arcs free. Forgetting the word pushes its 2^((n−1)(n−2)/2) completions onto unmarked tournament classes. The fiber above T is the directed Hamilton paths of T modulo Aut(T): relabel positions along a path to get precisely one completion up to its free action by automorphisms. Consequently the fiber size is H(T)/|Aut(T)|, not the raw count of vertices or of paths.

Refine this metagraph by recording the word, and connect two distinct words of the same host if their directed edge sets differ in a single deletion and insertion. They share n−2 directed edges, which form exactly two consistently directed blocks. The only new order is to interchange the blocks. Thus an exchange is possible exactly when the old path closes with its last→first arc, and it changes the cut of its directed Hamilton cycle. At the word level the exchange components are cliques of size n (one for each directed Hamilton cycle) and isolated open paths. After quotienting by automorphisms, a cycle orbit with stabilizer of order s contributes a clique on n/s cut states; nonclosing path orbits stay isolated. This supplies a canonical refinement and a deletion-compatible state construction: one can reroot inside a cut component before choosing which endpoint to delete, or record the stabilizer if the unmarked quotient merges cuts. It does not identify all paths with the same endpoints or assert edge exchange is the only meaningful move.

At order four the transitive host contributes one word. A cycle with a universal source, or with a universal sink, contributes three paths permuted freely and transitively by its triangle rotations, hence one tiling each. The unique strong type is rigid (its two degree-1 vertices and two degree-2 vertices each have a directed arc between them, so no nontrivial swap preserves orientation). In the representative with all forward arcs except 4→1 the paths are 1234, 2341, 3412, 4123 (one closed cycle’s cuts) and the open path 2413. Thus the five unrooted tiles are a K₄ plus a singleton in the marked exchange graph. Each of the three small fibers and the five-element one is a different unmarked isomorphism type, not a distinct marking available for an unmarked readout.

The same ordered-word exchange test applies to an undirected host when both directions of each word are allowed but **oriented** edge sets are compared. Ordinary undirected edge exchange can also reverse a block, so the clique decomposition is not a claim about all Pósa moves. A graceful spanning word uses each length 1,…,n−1 once. Closing it introduces the endpoint length d a second time. There are exactly two cuts preserving the graceful color set: the old closing edge and the other length-d edge. This recovers the archived graceful splice but makes the comparison exact: an uncolored directed cycle has a whole clique of cuts, whereas a graceful cycle obtained this way has just the two admissible cuts.

## A recursive port rule for graceful tree contractions

A graceful tree on labels 0,…,N contains the unique edge of color N, namely 0—N. Contract it to a root *. A fixed resulting labeled tree R has unchanged non-root edges and an attachment choice for each neighbor x of *: to 0 (length x) or to N (length N−x). A lift is automatically a tree, since splitting * in any fashion and adjoining 0—N preserves connectivity and restores one vertex and one edge. Reject R if its non-root edges repeat a color. For every complementary pair {d,N−d} with d≠N−d, the number of root neighbors in that pair must equal the number of missing colors in the pair. For the singleton d=N/2 (when present), the same equality applies. These conditions are sufficient: groups are independent and can use exactly the remaining colors.

In a feasible doubleton group, two neighbors yield two assignments, one neighbor gives a forced assignment, and zero gives one empty assignment. In a feasible midpoint singleton group an occupied port has two attachment choices of the *same* color. Hence the number of graceful lifts is exactly 2^k, with k the number of full doubleton groups plus one for an occupied midpoint. This is a labeled fiber law, not a proof that each requested tree shape has a graceful labeling; fixing an unlabelled target shape adds constraints across the groups. It does show which bits must be retained to undo this reduction. A doubleton group with both ports occupied attaches the complementary neighbors to the **same** endpoint (otherwise their colors coincide). Therefore if R is a path and * lies in its interior, a graceful path lift is **unique whenever it exists**: if the two ports are complementary, there is none; otherwise their color choices are forced apart from a possible midpoint, and the requirement of one port at each endpoint forces that last choice too.

## Square-sum paths: the first ambiguous interior port is exactly 118

For the square-sum graph Q_n on 1,…,n, fix an edge a—b and contract it, retaining the names of all other vertices. If the contracted path meets * internally with neighbors x,y, the only lifts are x,a,b,y or x,b,a,y (traversing the contracted word from x to y). Both occur exactly when **both x and y are common square-sum neighbors of a,b**. This is the exact two-page obstruction on the original edge. For b>a such a port x comes from the factorization
`b−a=(v−u)(v+u)`, where `x+a=u², x+b=v²`.
In particular port choices are determined by positive divisor pairs of like parity, followed by the range and distinctness tests. This is a different surviving bit from the complementary-length choice for graceful trees.

The first square-sum host with two pages on one edge is Q_118, uniquely on edge {3,78}, with common neighbors 22,118. Here the five relevant sums are 81,25,100,121,196; the two root-gap factorizations of 75 are 5·15 and 3·25. This is sharp even among actual **Hamilton paths**, not just local configurations: the following word through 1,…,118 except 3 and 78 ends in the formal port join 118,22. Replace that join by either 118,3,78,22 or 118,78,3,22. Both expansions are Hamilton paths of Q_118, with interior contracted root.

```text
12,88,108,61,83,113,112,84,85,36,13,68,101,43,57,64,105,91,53,116,109,87,82,39,42,102,67,77,92,104,65,56,44,100,69,52,117,79,90,106,38,62,59,110,86,35,46,54,115,29,20,80,89,107,37,27,94,75,25,11,14,50,31,33,16,48,96,73,71,98,2,23,58,111,10,6,19,81,63,18,103,41,8,17,32,49,95,5,4,60,21,28,72,97,47,34,15,66,55,26,74,70,30,114,7,9,40,24,1,99,45,76,93,51,118,22
```

Short finite replay of the lower threshold and both full paths:
```js
const n=118, sq=x=>Number.isInteger(Math.sqrt(x)), first=[];
for(let a=1;a<=n;a++) for(let b=a+1;b<=n;b++) if(sq(a+b)){
  const w=[];
  for(let x=1;x<=n;x++) if(x!==a&&x!==b&&sq(x+a)&&sq(x+b)) w.push(x);
  if(w.length>=2) first.push([Math.max(a,b,w[1]),a,b,w[0],w[1]]);
}
if(JSON.stringify(first)!=="[[118,3,78,22,118]]") throw Error("first two-page edge");
const base=[12,88,108,61,83,113,112,84,85,36,13,68,101,43,57,64,105,91,53,116,109,87,82,39,42,102,67,77,92,104,65,56,44,100,69,52,117,79,90,106,38,62,59,110,86,35,46,54,115,29,20,80,89,107,37,27,94,75,25,11,14,50,31,33,16,48,96,73,71,98,2,23,58,111,10,6,19,81,63,18,103,41,8,17,32,49,95,5,4,60,21,28,72,97,47,34,15,66,55,26,74,70,30,114,7,9,40,24,1,99,45,76,93,51,118,22];
for(const M of [[3,78],[78,3]]){
  const p=[...base.slice(0,-1),...M,base.at(-1)];
  if(p.length!==n||new Set(p).size!==n||p.some((x,i)=>x<1||x>n||i>0&&!sq(x+p[i-1])))throw Error("path");
}
```

This is an interior-seam theorem, not a claim that endpoint contractions cannot already be ambiguous or that all pairs of compatible paths can be connected by rotations. The archived radix-49 recursion saves parity plus endpoints; these new contraction moves save a different kind of seam and can be used without treating an index increment as a path extension.

## Three archive transfer checks

- [Mercator near-returns](https://github.com/eliottcassidy2000/math/blob/afa5ed4b82e993e4d6d4b92dbce45713dfd36779/01-canon/theorems/THM-4659-collatz-mercator-zeros-near-re-s-1-are-parity-matched-convergent-zeros.md): the parity condition identifies a return family but the signed residual chooses the member. Here recording only the existence of a return loses the actual cut; the explicit cut class is what permits deletion.
- [Imaginary-quadratic diagonal joins](https://github.com/eliottcassidy2000/math/blob/afa5ed4b82e993e4d6d4b92dbce45713dfd36779/05-knowledge/results/chanpak_mod8_synthesis_span3_20261115/README.md): the norm preserves an aggregated path-pair count, not the pair. The contraction rule gives a concrete inverse analogue: a fixed quotient carries a product of independent complementary pairs, and recovering one lift means choosing in each.
- [Endpoint-21 cubic carry](https://github.com/eliottcassidy2000/math/blob/afa5ed4b82e993e4d6d4b92dbce45713dfd36779/05-knowledge/results/overnight6_20260906_laurent_cubic_carry_referee.md): a first charge-compatible return can miss the target; the next return uses a primitive signed phase step. In the present setting the corresponding exact repair is not to multiply a scalar count, but to restore the specific seam bit at the first overfull port.
