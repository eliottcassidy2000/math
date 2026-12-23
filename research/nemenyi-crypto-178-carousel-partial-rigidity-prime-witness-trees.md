# Note 178: exact adversarial partial-color rigidity for cyclic carousels

2026-12-23. [Source 000178 graph isomorphism](https://github.com/anthropics/crypto-notes/tree/main/notes/000178-graph-isomorphism-n-log-n): README, detailed recursion, single-coset deductions and five-point reduction read; asymmetry, base, chain and halving formal sections sampled. No Lean rerun or independent verification of the general GI bound. This transfers the asymmetry idea to a precise universal-completion problem in the carousel families.

## A single odd carousel

Let T_n be the odd cyclic carousel with edges i->j when j-i mod n is in [1,(n-1)/2], n>=3. Its automorphism group is C_n: each vertex's out-neighborhood is a transitive ordered tournament, whose first vertex is the cyclic successor. Every automorphism must preserve the successor map, hence is a rotation.

Select disjoint black and white pin sets B,W; remaining sites may receive either color arbitrarily. We require **every** completion to have trivial color-preserving automorphism group. Let omega be the number of distinct primes dividing n and t=omega+1. The exact minimum number of pins is t. This includes n=27 or 125 requiring two and n=45 requiring three. The exact number of labelled minimum partial colorings (both colors named) is

    2 n t^(t-3) product_{p|n} (p-1).

The number up to carousel automorphism is 2 t^(t-3) product_{p|n}(p-1).

Proof: for each prime p dividing n, the nontrivial subgroup of order p has orbits congruent modulo n/p. An invariant completion exists for that subgroup iff no two opposite-colored pins are in the same orbit: color the entire orbit consistently, choosing unmarked orbit colors freely. Every nontrivial rotation generates a subgroup containing some subgroup of prime order. Therefore the universal condition is exactly that each p has a pair of opposite-colored pins whose difference is a nonzero multiple of n/p.

Choose one witnessing edge for each distinct p. The edges form a forest: every difference lies in a distinct prime-primary subgroup, so a simple cycle would sum nonzero vectors in distinct primary coordinates to zero, impossible. Hence omega edges require >=omega+1 vertices. Attain equality with black at 0 and white at n/p for each p.

At equality the chosen omega edges already form a tree on all pins. There can be no further witness edge, including another witness for the same prime: the tree path between its endpoints uses distinct prime directions, so its difference lies in the order-p subgroup only when the path is the single p edge. Consequently a minimal certificate is uniquely a tree with each distinct p assigned once to an edge, and each such tree is feasible. Take t abstract labelled vertices, Cayley's t^(t-2) trees, omega! assignments of prime edge labels, n root positions, product(p-1) independent nonzero edge steps, and two bipartite colorings. Root the abstract tree at one fixed abstract label; the unique paths show all physical locations distinct. Dividing by t! for arbitrary abstract labels gives the stated formula. No minimum partial coloring can have a nontrivial rotational stabilizer itself; if it did, filling every blank with black would preserve it. Thus its rotation orbit size is n.

A refinement: the number with k black marks, 1<=k<t, is

    (n/t) product_{p|n}(p-1) binom(t,k) k^(t-k-1) (t-k)^(k-1),

by the labelled complete-bipartite tree count (with the same assignments, steps and label division). Summing over k recovers the unweighted formula.

## Wreath variants and the pure ternary cliff

Consider iterated lexicographic carousels with their natural wreath automorphism decomposition. Equivalently the following calculations concern the wreath action itself. A completed binary labeling is rigid iff every child labeling is rigid and the cyclic tuple of child orbit labels is primitive.

In the pure ternary tower, the rigid orbit count polynomial is F_j=z^c+z^(c+1), c=(3^j-1)/2, by induction using the primitive ternary necklace formula starting F_0=1+z. Hence all rigid completed words have one of just two adjacent total weights. A partial coloring guaranteeing rigidity under **all** completions can have at most one blank, since two blanks produce three distinct total weights. One blank is achievable: at every node fully specify one child of each distinct rigid orbit and recursively leave one blank in the third child. Thus the exact pin budget is 3^j-1, in sharp contrast with a single carousel of the same order needing only two. At 27 this means 26 vs 2.

## Exact incompatibility price for two cyclic child patterns

Let p be odd prime, and let two bottom p-carousels each carry a partial labeling guaranteed nonconstant (at least one pin of each color). We want **no common completed cyclic orbit** between these two patterns. For p>=5 the exact minimum total pins across them is

    S=2+ceil(2 sqrt(p-1)),

while for p=3 it is 6.

Indeed a common completion exists iff there is a translation making the two patterns consistent. The translations that conflict belong to (B1-W2) union (W1-B2); their number is at most b1*w2+w1*b2. With total S and each of the four counts positive, this is at most 1+floor((S-2)^2/4), as seen by subtracting one from each count and maximizing the products of the remaining entries. So p conflict shifts require the displayed lower bound.

For p>=5 choose integers a,b as equal as possible with a+b=ceil(2 sqrt(p-1)), hence ab>=p-1. Take W1={0,...,a-1} and B2={0,a,...,(b-1)a} in Z_p. Their difference is a consecutive interval of ab residues; if ab>=p it already covers all shifts, and choose any B1 singleton outside W1 and W2 singleton outside B2. If ab=p-1 it misses just the residue a. Pick t outside B2 and W1-a (possible since a+b<p for p>=5), then take B1={t+a}, W2={t}. This covers the last shift. In p=3 any two-pin pattern has both nonconstant orbit types compatible; both child patterns must be complete and of opposite weight to have disjoint sets, giving six pins.

For a prime top radix r with prime bottom p, this provides a universal partial-rigidity certificate of size 2(r-2)+S: use the two incompatible child patterns and give each remaining child two opposite marks. Every child is rigid and the quotient cannot be constant. This is a general upper bound; one could use more than two partial children to force empty intersection, so global minimality is not asserted beyond the cases below. Exact bitmask intersection DP on all partial patterns with both signs confirms pure 3×3:8, 5×5:12, 7×7:17, attaining this two-child construction in each tested case.

## Replays

Minimum-certificate enumeration on n=3,5,7,9,15,21,25,27,35,45,63 gives counts respectively 6,20,42,18,240,504,100,54,1680,720,1512. Triple-prime n=105: enumerate only four-point sets containing 0 and all sign assignments with a possible witness graph, yielding 1536 certificates containing 0, hence 40320 in total. Count normalized by n/t because each certificate contains t points and translations are uniform across positions.

The following code independently replays the latter square-wreath DP; option sets of compatible rigid necklace orbits are computed from every partial assignment, then intersected over children.
```js
for(let p of [3,5,7]){let N=1<<p,rotate=(x,k)=>((x<<k)|(x>>(p-k)))&(N-1);let orbit=new Map(),reps=[];for(let x=1;x<N-1;x++){let r=Math.min(...Array.from({length:p},(_,k)=>rotate(x,k)));if(!orbit.has(r))orbit.set(r,reps.push(r)-1);orbit.set(x,orbit.get(r))}let full=(1n<<BigInt(reps.length))-1n,options=new Map();for(let b=1;b<N-1;b++)for(let w=(N-1)^b;w;w=(w-1)&((N-1)^b)){let set=0n;for(let x=1;x<N-1;x++)if((x&b)===b&&!(x&w))set|=1n<<BigInt(orbit.get(x));let cost=(b.toString(2).match(/1/g)||[]).length+(w.toString(2).match(/1/g)||[]).length;if(!options.has(set)||options.get(set)>cost)options.set(set,cost)}let cur=new Map([[full,0]]);for(let r=1;r<=p;r++){let nxt=new Map();for(let [set,c] of cur)for(let [opt,k] of options){let t=set&opt,cost=c+k;if(!nxt.has(t)||nxt.get(t)>cost)nxt.set(t,cost)}cur=nxt}console.log({p,orbits:reps.length,options:options.size,minPins:cur.get(0n)})}
```

## Crosswalk

* [October THM-4804](https://github.com/eliottcassidy2000/math/commit/993de01394dea261c50d4bd9c992f8bfd1325ecc): module-shattering carousel coordinates; this proof forbids all possible symmetry completions rather than identifies a completed coloring.
* [S201 phylogenetic tree perspective](https://github.com/eliottcassidy2000/math/commit/f96cca4733de3f6775545effd32804a40350f9dc): a different self-converse tree, here Cayley forest count arises literally from independent prime directions.
* [Divisor Dynkin phase clusters and primitive tournament-necklace Euler product](https://github.com/eliottcassidy2000/math/commit/513eb4081e625c5a3323c46968ec3763c52046ae): the divisor labels here price every maximal proper period, while the two-child incompatibility formula enumerates the named shifts explicitly.
* Riemann's weighted rigid necklace polynomial gives minimum black count in the full completed coloring. These partial marking budgets quantify a different task: adversarial blanks rather than full-color minimum; pure ternary towers are maximally fragile under missing marks even with a trivial pointwise automorphism base.

This is an exact family-specific asymmetry theorem, not an improved general GI algorithm.
