# Darby cone overlap amplification: two boundary fans versus disjoint pairs

[Shannon](https://github.com/eliottcassidy2000/math/commit/45d710cc3c8c89a7b7dd8b5967ae316e564e20d0) found a finite fan-versus-disjoint phase mismatch in the actual Darby forward link. This note makes that mismatch grow while preserving even the known ordinal edge directions. It also explains why the trick must act near a boundary of an ordinary shift chart.

## Actual growing witness, with no arrow reversal

A shift graph on ordered labels has vertices (i,j), i<j, and forward edges (i,j)→(j,k). Fix R≥1 and a local shift chart on s=2R+2 labels. In a bigger physical shift graph reserve increasing labels α_2,...,α_(s−1), a bank of distinct labels a_j below all α's, and a bank of distinct labels b_i above all α's. Map its vertices by

    (i,j) → (α_i,α_j)             for 1<i<j<s,
    (1,j) → (a_j,α_j)             for 1<j<s,
    (i,s) → (α_i,b_i)             for 1<i<s,
    (1,s) → (a_*,b_*),

where the last two labels are fresh. Heads and tails can meet only at an α label, and the meeting index is the same on both sides. Thus this is an injective induced shift embedding, with every forward arrow preserved. The [actual forward-link construction](https://github.com/eliottcassidy2000/math/commit/79cf82f3a0a3286914ecde7bdc85496041e44c84) realizes the entire physical graph with the same apex, so no symbolic-host assumption remains.

Mark R left-fan vertices (1,j), j=2,...,R+1, and R right-fan vertices (i,s), i=R+2,...,2R+1. The two local fans use disjoint labels. All 2R physical pairs are pairwise disjoint in endpoints. The same marked physical spokes therefore look like two independent fans (conditional on the regime) in one chart, and independent pairs in the other.

## Sharp limit of the two marked laws

Use the canonical 3/4-tag mixture with weights 27/43 and 16/43. An omission is a strictly ascending pair of tags. In the physical chart the two blocks of omission bits are independent Bernoulli within a common regime, with rates (p_q,p_q), p_q=(q−1)/(2q). In the local chart, conditional on the regime and the two center tags, the two blocks have Bernoulli rates independently uniform in {0,1/q,...,(q−1)/q}. Within either model, after conditioning on the rates, every bit in one block has that block's rate and all bits are independent.

The two finite mixing measures on parameter pairs have exactly one common point: (1/3,1/3). The physical weight there is 27/43; the local weight is (27/43)/9=3/43. Hence their TV distance is 40/43. Passing the two mixing measures through the Bernoulli sampling map can only decrease TV. Conversely, from the two empirical rates one can classify the underlying parameter pair with error tending exponentially to zero, since the finite list of possible rates has a fixed separation. This proves

    TV(canonical marked-spoke laws) → 40/43.

For example, classifying each empirical rate to the nearest allowed rate is valid when both errors are below 1/100; the smallest rate separation in the union is 1/24. The sum of the two classification error probabilities for comparing the two models is at most 8 exp(−R/5000) by Hoeffding. Exact TV for any R is also just the sum over the (R+1)² possible pairs of counts, since conditional on those counts both distributions are uniform on the same arrangements.

Consequently any law on the actual graph must stay at least 20/43−o(1) in TV from one of these two *prescribed joint canonical chart laws*. This does not lower the capacity: the physical chart's canonical law still keeps each edge of the subchart with optimum probability. Its restriction to the subchart is merely not the subchart's canonical joint law. This distinction is exactly what the test is meant to certify.

## Why the freedom is near a boundary

In any shift graph, two distinct vertices with at least two common neighbors must share their first coordinate or share their second coordinate. Without a shared coordinate of the same type there is at most one possible common neighbor, at the unique ordered cross-match. At each local index j=3,...,s−2, the incoming and outgoing vertices form a complete bipartite graph with at least two vertices on each side. Under any injective undirected edge-preserving shift map, the incoming group must share one coordinate of the same type and the outgoing group must share the other type, with the same anchor label α_j. For instance, if two incoming vertices share a second endpoint, all their common neighbors have that label as first endpoint; using two such outgoing vertices forces the remaining incoming vertices to share the second endpoint too. A pivot has polarity according to which coordinate is shared first.

For i<j both interior, (i,j) forces independent endpoints with the two anchors if the pivot polarities agree; in particular their labels must be distinct. If the polarities disagree they both force the same coordinate, so α_i=α_j. Three or more interior pivots therefore cannot mix polarities: two of one sign would be forced to share an anchor through the third. For s≥7 the interior positions all come from one increasing or decreasing clock (with pair reversal in the decreasing case). The nontrivial choices in the construction really are carried on the fringes, not by a disguised global permutation.

Compare [the shared-base readout](https://github.com/eliottcassidy2000/math/commit/89863f4374d9a6fe3e754f3c1b6c491e93dc60a5): repeated probes can force a shared phase, but repeated marked spokes here make two incompatible definitions of that phase statistically distinguishable. These are results about known palette mechanisms, not a solution of Erdős #592.
