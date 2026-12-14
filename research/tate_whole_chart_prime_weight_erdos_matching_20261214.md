# Prime-weight diagonal chart erasures are exactly an Erdős matching problem

In the [whole-chart erasure problem](https://github.com/eliottcassidy2000/math/commit/2ff9a8a0d53f07afd0d304a3eea07f3de428781c), a bank consists of distinct fixed diagonal supports on g coordinates. Every t survivors must repair the dyadic comparison for every irreducible anchor. Let r be the common weight.

## Equipartition dictionary

The [anchor-independent diagonal criterion](https://github.com/eliottcassidy2000/abstract-structures/commit/cd13fe5576ab6822137e603e3ca338f703f1c807) says to group coordinates by their joint membership words. Repair holds exactly when the nonempty cell sizes have gcd one: a surviving anchor subfield of degree d forces each cell dimension to be a multiple of d, and conversely a common divisor can be realized.

A failing survivor family is therefore a family of unions of blocks of one common p-equipartition, for some prime p dividing gcd(g,r). Split each cell into p-blocks for one direction; no block is split in the other. This gives an exact extremal criterion for composite weights too: a bank intersects the \( \binom{g/p}{r/p} \) allowed unions of each p-equipartition in at most t−1 marks. Averaging uniform p-equipartitions gives
\[
 |\mathcal B|\le
 \left\lfloor (t-1)\binom gr/\binom{g/p}{r/p}\right\rfloor
 \quad\text{for every prime }p\mid\gcd(g,r).
\]
For g=8,r=4,t=4 this independently gives the sharp upper bound 35; for t=3 it only gives 23 versus the sharper Klein bound 20. The full bank needs exactly \(1+\max_{p\mid\gcd(g,r)}\binom{g/p}{r/p}\) survivors when the prime set is nonempty, in agreement with the parallel equipartition observation.

## Prime weight

If r=p is prime and p does not divide g, each mark alone suffices. If p divides g, any two different p-sets with a nonempty intersection already suffice: the gcd divides both p and their strictly intermediate intersection size. Pairwise disjoint supports fail because the cells are the p-sets and the leftover, also divisible by p. In other words **failure of t survivors is exactly a t-edge hypergraph matching**, in both directions.

For p=2 and p=3, if \(g\ge pt\), the exact maximum bank size is
\[
 \max\left\{\binom{pt-1}{p},\ \binom gp-\binom{g-t+1}{p}\right\}
\]
by [Erdős and Gallai's graph theorem](https://users.renyi.hu/~p_erdos/1959-10.pdf) and [Frankl's triple-system theorem](https://arxiv.org/abs/1205.6847), respectively. The extremal designs are all p-sets on pt−1 sites or all p-sets meeting a fixed t−1 sites. When \(g<pt\), the full bank works whenever the survivor condition is nonvacuous. For prime p≥5 the design problem is exactly the corresponding Erdős matching extremal problem on the divisible sizes, not a new proof of that conjecture.

At eight sites with rank-two masks, t=2,3,4,5 gives **7,13,21,28**. At twelve sites with rank-three masks the same t gives **55,100,165,220**. Mixed banks of different prime weights optimize separately: a failing t-family cannot mix distinct prime weights since the cell gcd divides every weight represented. In addition, a weight coprime to g can be admitted in full. This argument does not apply to a mix of composite weights sharing a prime.

The [Klein chart spectrum](https://github.com/eliottcassidy2000/math/commit/2ff9a8a0d53f07afd0d304a3eea07f3de428781c) counts distinct physical masks; so does this result. No quotient by complements is taken. In a finite check, all 119,727 survivor families of sizes one to three at \((g,p)=(4,2),(6,2),(8,2),(10,2),(6,3),(9,3)\) agreed under the gcd test and the disjointness test.
