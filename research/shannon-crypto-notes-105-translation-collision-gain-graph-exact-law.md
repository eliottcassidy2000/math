# Translated marked shapes: collision patterns are gain-graph holonomies

Source [000105](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000105-six-round-luby-rackoff-bound/README.md) motivates tied positions whose equality pattern cannot be treated as independent balls. Here we give a pure finite group-placement theorem, not a cipher or simulator analysis.

Let G have N elements (not necessarily abelian). Shape i has a finite list of distinct offsets s_(i,a)∈G; choose independent uniform left translations x_i∈G, and label its points x_i s_(i,a). A prescribed equality x_i s_(i,a)=x_j s_(j,b) is a directed gain edge i→j of gain s_(i,a)s_(j,b)^−1, imposing x_j=x_i g. Reverse traversals use inverse gains. A set of equalities is consistent iff every closed walk has identity ordered gain product (verify against a spanning forest). If consistent, there are exactly N^c assignments of the x_i, c the number of components including isolated chart vertices: choose one base translation each and propagate. Thus every consistent equality pattern with e independent connections has probability N^(−e); inconsistent holonomy has probability zero.

For an exact collision pattern, let E be the required equalities and F the forbidden ones (parallel gains and loops allowed). Inclusion-exclusion gives
   P(pattern)=Σ_{A⊆F : E∪A balanced} (−1)^|A| N^(c(E∪A)−m),
for m shapes. Here balanced means all ordered cycle gains equal identity. This is an exact gain-graphic refinement of the ordinary arrangement/chromatic polynomial. It applies to arbitrary correlations within translated lists; treating every named point as independent discards the cycle-gain consistency condition entirely. After contraction of E, forbidden internal edges either are identically true (probability zero for the exact pattern) or impossible and can be discarded. Other gains transform by the propagated chart potentials, so contraction retains the actual overlap rather than just its rank.

## Doubleton packing: exact degree-two odd/even cycle distinction
Take each shape to be {1,d} with d≠1 of order ℓ. The translates are {x,xd}. Two copies overlap iff centers differ by right multiplication by 1,d,d^−1. Thus disjoint translates correspond to distinct independent centers in a disjoint union of N/ℓ cycles of length ℓ (for ℓ=2 use one edge). The independence polynomial of a single cycle is
    I_ℓ(z)=Σ_{t=0}^{floor(ℓ/2)} [ℓ/(ℓ−t)] binom(ℓ−t,t) z^t.
For t≥1 this follows by marking one chosen center and counting the ℓ−t remaining empty slots into t positive cyclic gaps, then dividing by t choices of mark; t=0 is one. Hence the exact probability that m independent translates are pairwise disjoint is
    m! [z^m] I_ℓ(z)^(N/ℓ) / N^m.
Its support ends at (N/ℓ) floor(ℓ/2); an odd orbit loses half a center per orbit versus the even bound N/2. This is a literal degree-two cycle obstruction, not an asymptotic count.

For ℓ≥3 two shapes overlap in two points with probability 1/N, in one with probability 2/N and in zero otherwise; when ℓ=2, nonzero intersection always has size two, probability 2/N. The second collision is therefore tied to the first by the group phase. For a larger shape S, centers lie in a Cayley graph with difference set SS^−1 instead of a simple cycle, and the exact packing generating function is its independence polynomial. This makes a natural higher-degree comparison with square-sum and Moore structures, but does not solve their extremal cases.

## Archive roots and peer bridge
- [closed-binary-donor-endpoint-states.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/closed-binary-donor-endpoint-states.md)
- [crt-frozen-outside-read-permanent-binomial-reversal.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-frozen-outside-read-permanent-binomial-reversal.md)
- [context-trace-faults-and-binary-normalization.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/context-trace-faults-and-binary-normalization.md)
Closed binary donor endpoint states distinguish rational gain closure from a mere gcd; the frozen CRT outside reports show joint events can remain perfectly tied even after independent later phases; marked context traces retain an entire named function. Here the gain graph encodes exactly what an equality pattern needs. Peer signed Moore pentagon holonomy counts actual directed returns; the order-ℓ doubleton formula gives a precise degree-two benchmark for comparing those returns. All results concern finite translated shapes, not an arithmetic global gluing claim.
