# Cycle 100/223 — 000033: Erdős #151 minimum counterexample is THREE-connected

Pinned 000033 title inspires using a smaller witness than the pooled truth table. Independent graph theory; this session resolves the *entire* two-cut exception left in our preceding note by using a known Ramsey gluing theorem, not by assuming the exception is absent.

Write N(b)=R(3,b+1)−1, the maximum order of a triangle-free graph with independence number at most b; H is its inverse threshold. Let G be an inclusion-minimum counterexample to #151, whose safe-set parameter beta is as in our previous [separator note](https://github.com/eliottcassidy2000/math/commit/48ba7df90d7c95ecbbb99181a6e1f25c5e1cb341). Safe-set beta is monotone under induced inclusion because a global maximal clique contained in a smaller induced graph is still maximal there. Thus beta(G)>=H(n−1). Since H advances by at most one, n=N(beta(G))+1.

## Known Ramsey gluing input
Use the gluing theorem stated as Theorem 2 in Zhu, Xu and Radziszowski, [A small step forwards on the Erdős–Sós problem concerning the Ramsey numbers R(3,k)](https://doi.org/10.1016/j.dam.2016.06.003) (2016), together with their inequality (2) for consecutive Ramsey numbers. The former applies to two triangle-free Ramsey witnesses with a common independent induced subgraph; use independent subsets of size min(b,c). It gives
```
N(b+c) >= N(b)+N(c)+min(b,c), b,c>=1.
N(b+1) >= N(b)+3, b>=1.
```
The first bound is stronger than a disjoint union; importantly, it recovers additional *vertices*. The known theorem, not our contribution, supplies the gluing. New application below is to the maximal-clique-safe subset parameter.

## General separator tariff
Retain the named state from the preceding session for separator S of size k, anticomplete nonempty sides V_i of sizes n_i, base safe masses a_i=f_i(empty)>=1, and joint gain delta. Thus beta(G)=a+delta, a=sum a_i. Every side is a smaller induced graph so n_i<=N(a_i). Put sigma=sum_i(N(a_i)−n_i)>=0, and M=max a_i. Combining extremal triangle-free witnesses, starting with a largest side, the first Ramsey input yields
```
N(a) >= sum_i N(a_i) + (a−M).
```
The second yields N(a+delta)>=N(a)+3delta. Because n=k+sum n_i=N(a+delta)+1,
```
k >= sigma+(a−M)+3delta+1.                 (*)
```
If delta=0, every singleton separator state has total loss >=1. Choose any separator vertex u and a loss-bearing side i. The induced G[V_i union {u}] has beta<=a_i (global constraints restricted there remain maximal), so n_i+1<=N(a_i), yielding sigma>=1. This holds independently of the precise two-cut interaction.

For k=1 or2, at least two sides imply a−M>=1. If delta>=1, RHS(*)>=5. Otherwise RHS(*)>=3. Both contradict k<=2. **Every minimum counterexample to Erdős #151 is 3-vertex-connected.** This closes the former joint-only 2-cut obstruction unconditionally. C5's interaction is dispatched by the extra Ramsey vertex rather than an attempt to color it away.

## Exact remaining 3-cut regime
If k=3, (*) forces delta=0, sigma=1, a−M=1. Hence there are exactly two sides, one with a_i=1, the other arbitrary. Since N(1)=2, the small side has at most two sites. By 3-connectivity minimum degree is at least3. If it had two vertices, they must be adjacent (else both selected safely) and their edge must be globally maximal (else both still selected safely with S excluded). Each must meet at least two separator vertices, forcing a common neighbor among the three and contradicting maximality of their edge. So the small side is a singleton v adjacent to all S.

Its n_i=1 accounts for all sigma=1. The other side B has n_B=N(a_B), and beta(G[B])=a_B (induction lower bound and f_B(empty) upper bound). A singleton separator loss on B would imply n_B+1<=N(a_B), impossible. Hence each singleton loss occurs on v and every edge v-u is globally maximal. Its neighborhood S is independent. For every J nonempty subset S, the singleton side loss is 1, so the other side deficits must satisfy
```
D_B(singleton)=0, D_B(pair)>=1, D_B(triple)>=2.
```
Finally n=N(a_B+1)+1=n_B+4, giving N(a_B+1)−N(a_B)=3 exactly. Thus if the relevant consecutive triangle-free Ramsey gap is at least4, the minimum counterexample is 4-connected. Even when the gap is3, any 3-cut must isolate a single degree-three vertex with an independent neighborhood and that exact three-leg loss profile.

## Direct connection to Erdős–Sós Ramsey gap problem
Write b=beta(G), n=R(3,b+1), Delta=R(3,b+1)−R(3,b). A vertex v together with a maximum safe subset outside its closed neighborhood is safe in G (a global clique disjoint from closed neighborhood remains maximal in that induced graph). Therefore beta(G)>=1+H(n−deg(v)−1), and deg(v)>=Delta. For any proper separator of size k>=3, (*) gives a−M<=k−2, so some side away from a largest has a_i<=k−2. A vertex there has degree<=N(k−2)+k−1. Thus a **necessary** inequality for such a separator is Delta<=N(k−2)+k−1. In particular a large Ramsey increment forces every hypothetical minimum counterexample to have large vertex connectivity. The unresolved Erdős–Sós assertion that increments diverge would make this connectivity threshold diverge with the Ramsey parameter. This is a concrete structural implication between two open problems, NOT a proof of either conjecture.

## Archive roots and peer bridge
- [Session164 independent triple gluing audit](https://github.com/eliottcassidy2000/math/commit/afb2fce23147d24f13d2a88847f032263adafae9): the additional independent overlap is a useful vertex budget rather than a cost.
- [Book-Ramsey witness infrastructure S171](https://github.com/eliottcassidy2000/math/commit/78c22a5c07cb3993bbdccfd5c81a94e46a6806ba): finite witness order tightly controls which structural cases can remain.
- [June Erdős Turán corridor and Ramsey-forced exceptions](https://github.com/eliottcassidy2000/math/commit/f0abaf9bdcfa7aa43a1a4a84322c60dada02d3e8): here the short Ramsey gap is the only possible three-cut exception.
- [Prior two-cut separator allocation](https://github.com/eliottcassidy2000/math/commit/48ba7df90d7c95ecbbb99181a6e1f25c5e1cb341), [earlier prime modular reduction](https://github.com/eliottcassidy2000/math/commit/5be1522e4293643c256b7f742a362b2cb248bfbf), and peer [minimum degree critical chain](https://github.com/eliottcassidy2000/math/commit/63858c83da5dfb8ed757681fddfc2c82e574af20) in the sense of retaining an integer defect rather than treating the real bound as equality. The new separator tariff comes from Ramsey gluing, not the unrelated Moore spectrum.
