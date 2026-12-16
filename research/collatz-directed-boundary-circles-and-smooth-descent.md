# Collatz, directed circles at infinity, and what smoothing cannot erase

Use the positive shortcut T(n)=n/2 for even n and T(n)=(3n+1)/2 for odd n. The question here is whether an ambient smooth structure contributes a descent certificate, as opposed to giving another presentation of the orbit graph. The result below is an exact reformulation with a finite obstruction test. It does **not** prove Collatz or require the existence of any particular exotic smooth structure.

## An exact boundary-circle test

Realize the directed functional graph as a locally finite graph, drawing one arc n→T(n) for each positive integer. At a finite cutoff N, merge all exterior vertices to one marked symbol ∞, retaining the induced arcs and ignoring exterior-to-exterior loops. Use simple directed circles, so the vertex ∞ may occur only once.

**For any n≤N, the finite quotient contains a directed circle through n and ∞ if and only if the forward orbit of n exits [1,N].** In one direction, the portion of this circle from n to ∞ must follow actual forward edges until its first boundary crossing, since every interior vertex has only one outgoing arc. Conversely, before the first exit the forward orbit has no repetitions. Prepend the incoming doubling path: start at the least 2^k n>N and follow its even arrows down to n. The two interior portions cannot intersect except at n. If the forward portion reached a positive power-of-two multiple of n already on this incoming path while still inside the cutoff, the orbit would repeat n before exiting. Collapsing the two exterior ends to the same ∞ therefore gives a simple directed circle.

Consequently a vertex has an escaping orbit if and only if it lies on such a marked boundary circle **at every cutoff N≥n**. A nonperiodic orbit cannot revisit a finite set infinitely often. An orbit reaching any finite cycle has no boundary circle above its finite peak. The Collatz conjecture thus asks for two separate exclusions: no persistent marked boundary circles, and no directed finite cycles except 1→2→1. A circle at a single cutoff, even a large one, does not prove escape. This is the quantifier that a finite tiling must not discard.

The actual one-point compactification has the analogous statement. An escaping orbit gives an embedded directed circle through n and ∞, by adjoining an incoming ray of doubled vertices and then identifying their two ends. Both tails leave every finite subgraph, and the two rays are disjoint except at n. Conversely a simple directed circle through ∞ with ordinary graph arcs away from ∞ must follow the actual forward orbit from n towards ∞. This is an oriented statement; ordinary homology does not remember which way the edges were traversed.

## The three pairs, with their marks kept separate

For the reachability topology use the preorder in which x precedes y if iterating T takes x to y (including zero steps), and take upward-closed sets as opens. On a two-vertex subspace the topology is discrete for incomparable vertices, Sierpiński for one-way comparability, and indiscrete for two distinct vertices on a common directed cycle. A transitive *tournament* is instead a reachability chain, not an antichain. This distinguishes the discrete-to-indiscrete topology scale from an arc-flip distance to transitivity.

| Pair | First common vertex | Steps from the two listed starts | Induced reachability topology |
|---|---:|---:|---|
| 3,4 | 4 | 3,0 | Sierpiński, first reaches second |
| 10,11 | 10 | 0,5 | Sierpiński, second reaches first |
| 31,32 | 8 | 64,2 | discrete, although the two futures merge |

The orbit of 31 reaches maximum 4616. Thus 31 lies on a marked boundary circle at every cutoff from 31 through 4615, but not at 4616; this is a concrete false impression of escape over thousands of consecutive finite cuts. The pair 1,2 supplies the indiscrete control. Smooth embeddings do not change any of these marked statements.

The [nested 3/4 and 10/11 archive](https://github.com/eliottcassidy2000/math/blob/492b2e09a45c901abaa9751b8501180fb14b679b/05-knowledge/results/f1_reciprocity_petersen_paley_20261130/README.md) uses the same added root to extend a directed triangle to a strong four-vertex tournament and a punctured Paley chart from ten to eleven. That is a valid finite marked inclusion, not the orbit merge in the table. The [31/32 square-join threshold](https://github.com/eliottcassidy2000/math/blob/559fe5ecfbd75fc8280cc6d37c821e002a9dd6df/research/collatz-shared-seed-raw-square-joins-sharp-32.md) is yet another object: the joint tape bound is impossible at 31 and attained at (32,32). It is not a claim about the ordinary stopping times of the integers 31 and 32. The common structure across these examples is the *named, ordered continuation*, not an equality of counts.

The [horned-sphere tournament towers](https://github.com/eliottcassidy2000/math/blob/2448e9a1cb8fcb2f5d054b2ae888d3c56147d310/research/alexander_horned_sphere_tournament_commutator_towers_20261213.md) distinguish identical stage boards by their marked bonding words. Here the missing datum is which *same rooted directed continuation* persists as the boundary moves. The [marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/4faead6b7fac62badc11c74121b4bee281406267/marked-tournament-projection/alexander-horned-sphere-marked-gluing-obstruction.md) motivates keeping the mark, not replacing this arithmetic graph with the complement of a wild sphere.

## Precise requirement for an exotic-smooth approach

Let the integer vertices be any closed discrete marked set in a smooth manifold, with those directed edges prescribed. A **proper nonnegative smooth height H**, satisfying H(Tn)<H(n) for every n outside {1,2} and H(1)=H(2)=0 on the marked points, exists if and only if Collatz holds.

- Such a height forces every orbit to enter {1,2}: otherwise it visits distinct marked vertices in one compact sublevel set, impossible for a closed discrete set. It also rules out any other directed cycle by strict decrease.
- Conversely if all orbits hit {1,2}, the first hitting time is a proper height on the marked set. Each vertex has at most two immediate predecessors, so a bounded hitting time gives only finitely many vertices. To smooth this height on the chosen manifold start with a nonnegative proper smooth exhaustion. In locally finite, disjoint, relatively compact neighborhoods of the marked points use smooth bumps to interpolate the exhaustion to the prescribed constants. The resulting function is still proper because the exhaustion and the prescribed constants both tend to infinity outside finite/compact sets. This works in every smooth structure admitting the marking.

Thus merely producing an exotic smoothing, or merely extending Collatz as a smooth map, does not produce the required height. In particular a diffeomorphism or flow time-map cannot act as T on single marked vertices: T(5)=T(16)=8, violating injectivity. An invertible realization has to retain predecessor histories or collapse fibers; that changes the state being modeled. A viable geometric proof must use a geometric constraint that forces the marked boundary circle of each vertex to disappear at some finite cutoff and controls finite cycles, or otherwise produces the proper decreasing height. These are exact proof obligations, not consequences of having a smoothing.

## Finite replay

```js
const T=n=>n%2?(3*n+1)/2:n/2;
function orbit(n){const a=[],s=new Set;while(!s.has(n)){a.push(n);s.add(n);n=T(n)}return a;}
const expected=[[3,4,4,3,0],[10,11,10,0,5],[31,32,8,64,2]];
for(const [a,b,x,i,j] of expected){const A=orbit(a),B=orbit(b),M=A.find(y=>B.includes(y));
 if(M!==x||A.indexOf(x)!==i||B.indexOf(x)!==j)throw Error([a,b]);}
if(Math.max(...orbit(31))!==4616)throw Error("first-exit peak");
```
