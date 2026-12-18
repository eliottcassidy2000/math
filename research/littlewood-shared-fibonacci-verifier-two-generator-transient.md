# A shared Fibonacci verifier with two exact-level generators

Two exact levels can share the same recurrence rather than occupy separate boards. This compresses the [alternating Fibonacci construction](https://github.com/eliottcassidy2000/math/blob/b299d2ca160fb0640dbcc76dd84e7a0882580f6a/research/littlewood-alternating-fibonacci-verifier-compressed-transient.md) to a slope-two, period-one example with P probes, at most 2P−4 rival supports, and onset asymptotic to φ^(2P−5)/5. It is a simple recurrent construction, not a global lower bound on probe efficiency; [the matrix construction](https://github.com/eliottcassidy2000/math/blob/cab3d1fca3f7a896c9f16404e2652637ca2a82dd/research/riemann-singleton-multicover-superexponential-onset.md) attains a larger onset order.

Take n=P−1≥5 alternating probes u_1,…,u_n in chambers A and B, placing a balancing probe in the chamber opposite u_n. Include B and its complement as failure supports. Leave u_1=x and u_2=y independently free. For i=3,…,n force its weight to equal the sum of earlier weights from the opposite chamber. As before, to enforce weight(U)=weight(V) for U⊆A,V⊆B, include (B without V) union U and its complement. At total cost 2k all these tests are exact half-sums and are equivalent to the specified recurrence plus the balancing equation.

After probe 3 the chamber totals are x+y and y. From then on they evolve as (L,S)→(L+S,L), with L always the chamber of the most recent probe. Thus the larger total after probe n is

    Q_n = F_(n−2) x + F_(n−1) y.

The balancing weight is the nonnegative difference of the chamber totals for every x,y≥0. All other weights are nonnegative integral linear forms in x,y. Conversely, any integer cover with zero defect yields nonnegative integer x,y as its first two weights, and all other weights are forced. Hence the exact-cost monoid is precisely ⟨F_(n−2),F_(n−1)⟩. The fractional slope is two, by the complementary pair lower bound and normalization of any nonzero feasible seed pair.

The generators are coprime. The first permanent zero-defect level is therefore (F_(n−2)−1)(F_(n−1)−1) ~ φ^(2P−5)/5 by the two-generator residue calculation. The support count is at most 2+2(n−2)=2P−4. In particular P=8 gives the monoid ⟨5,8⟩ and onset 28, improving the separate-chain version's 13 probes. This is for repeatable singleton probes, not fixed cellular-automaton offsets.
