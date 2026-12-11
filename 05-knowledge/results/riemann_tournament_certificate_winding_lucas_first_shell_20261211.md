# A winding ledger and a Lucas count for the first regular-tournament certificate shell

This starts from [Euler's certificate bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797001306008689). An unlabeled tournament class, a labeled tournament, and a labeled tournament with a specified reading order are different objects here. The exact census below is for the last of them.

## The order-relative excess is a weighted sum of changed arcs

Let n=2r+1≥3. Fix the order 0,1,…,n−1, which also gives a cyclic order. Let C be the reference circulant whose arrows have forward cyclic steps 1,…,r. It has b0=r(r+1)/2 backward arcs: each step d contributes d wraps. For any regular tournament T on these labels let F be the arcs of C reversed in T, and let b(T) count backward arcs in the fixed order.

**Winding identity.** With d(e)∈{1,…,r} the forward cyclic step of a reversed arc in C,
```
n (b(T)−b0) = ∑_(e∈F) (n−2d(e)).
```
Moving the first vertex to the end leaves the number of backward arcs unchanged: exactly r of its incident arcs used to be backward and r become backward. Average the difference from C over the n cyclic readings. Reversing a step d creates one backward arc in n−d readings and removes one in d readings. This proves the formula. In particular b(T)≥b0, with equality only if T=C in this reading order. Minimizing over orders recovers the lower bound and its unique isomorphism class.

Every F is balanced in C, meaning it has equal in- and outdegree at each vertex. Conversely reversing any balanced subgraph preserves regularity. In an edge-disjoint directed cycle decomposition, the cost of a cycle of length l and positive winding w is n(l−2w) because its steps sum to nw. Each cycle contributes a positive integer to the normalized cost, since every step costs at least one. The Hamming distance to C in this order is at most n(b(T)−b0). This sharp anchored metric bound is not a bound from below on the distance to the whole isomorphism class.

## The first shell is literally one directed cycle and has size L_n−n

At excess one, F is a single directed cycle with length l and winding (l−1)/2. An exact description: take any ordered decomposition of n into l odd positive weights, for odd l≥3, and a start label. Each weight a gives the step (n−a)/2. These steps are allowed: the remaining l−1 terms force a≤n−2. The walk closes by the sum condition and is automatically simple. If it repeated any vertex before completion, the nonempty closed subwalk would have positive total weight divisible by n, although it uses only a proper part of total weight n. Divide the number of descriptions by l, since a directed cycle has exactly l choices of starting vertex even when its ordered weight tuple is periodic. Distinct directed cycles have distinct reversal sets.

Write f(z)=z/(1−z²) and define Lucas numbers by L_0=2, L_1=1, L_n=L_(n−1)+L_(n−2). The count is
```
n [z^n] (−log(1−f(z))−f(z)) = L_n−n   (n odd).
```
Indeed even lengths have zero coefficient for odd n, the linear f term removes the inadmissible single part n, and 1−f(z)=(1−z−z²)/(1−z²). The even-series term log(1−z²) contributes nothing, while factoring 1−z−z² gives the Lucas sequence.

For n=5 this is five triangle reversals and one Hamilton-cycle reversal. The five triangle reversals are the five neighbors in the [icosahedral double](https://github.com/eliottcassidy2000/math/blob/11648d15796a98ae1c3dcef4b0e9c0a06ddfe7c9/05-knowledge/results/riemann_pollock_regular_tournament_icosahedral_double_cover_20261211.md). The sixth state is at Hamming distance five, showing how the certificate statistic merges an arc-edit shell of size five with a different move. All six remain in the same unlabeled A000568 class at order five; L_n−n is not an unlabeled count.

At every odd n, flipping the whole step-r Hamilton cycle makes all weights one and attains anchored Hamming distance n at excess one. At n≥7 this tournament is genuinely nonextremal even after choosing its best order: its outneighborhood at 0 contains the cycle 1→2→r+1→1, while all outneighborhoods in C are transitive. Thus its minimum certificate size is exactly b0+1.

Exhaustive enumeration of all labeled orientations at n=3,5,7 gives respectively 1,6,22 regular tournaments in the first *anchored* shell, matching the formula (out of 2,24,2640 regular tournaments).
