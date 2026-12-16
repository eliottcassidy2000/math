# Exact Beatty support of the two first-drop exits before 111

This extends [Shannon's sharp undecided count](https://github.com/eliottcassidy2000/math/blob/c2aa68031a65e4cbaeb227b985c63bcadc6c6ce3/research/collatz-first-hit-coefficient-race-polynomial-tail-and-phase.md) and uses [Euler's pointwise uniform signed transfer](https://github.com/eliottcassidy2000/math/blob/3b2a6ee966c1c509c9562a20960c5fa3940a9ddb/research/collatz-coefficient-race-uniform-through-logarithmic-depth.md). It distinguishes which event and closing token can terminate the race, rather than counting only unresolved classes.

Write α=log_3(2), q=floor(αm), θ=αm−q, and k=m−q. Let D_j(m) count length-m parity words with their first coefficient drop at step m before any 111, with closing token 1^j0. Only j=0,1 are possible. An exact support test is
```
D_j(m)>0 iff  q≥j,  q−j≤2(k−1), and θ≤(j+1)α−j ,   j=0,1.
```
For m≥19 the capacity conditions are automatic, so 0-exits occur exactly when θ<α and 10-exits exactly when θ<2α−1 (endpoints cannot occur then). Across *all* m, the union of drop times is 1 together with {ceil(l/α): integer l≥1}. Thus its natural density as a set of times is α. Time 128, for example, has no coefficient-drop exit despite over 96 billion new triple exits.

Proof: A drop must occur on an even step, so α(m−1)≤q<αm and hence the odd count is exactly floor(αm). A completed 110 token increases the budget from its starting boundary, so cannot close a first drop. Before the final token there are k−1 complete tokens, with q−j ones. They can fit iff 0≤q−j≤2(k−1), and their endpoint budget is (j+1)α−j−θ. For nonempty prefix that budget cannot be zero by irrationality. Every multiset of legal tokens of positive total budget has at least one ordering with positive prefix budgets: cyclically rotate any ordering immediately after its unique minimum partial budget, using partial indices before its endpoint. Prefixes inside tokens only increase before the final even. The empty-prefix equality gives m=1 and 2 with closing tokens 0 and 10 respectively. This proves the exact support. For all m≥19, 3 floor(αm)≤2m−2 since α<12/19; for m<19 the only candidates in the floor-jump set failing the 0-capacity test are 2,5,8, all of which admit 10 by the exact test. The floor-jump set is exactly ceil(l/α) for l≥1, and m=1 accounts for the empty 0-case. The small checks here can be made with integer comparisons 3^q versus 2^m.

## Size of each nonempty exit class

Uniformly across sufficiently large times where an exit class j is nonempty,
```
D_j(m) = Θ(ρ^m / m^(3/2)),     ρ = 1.28270907383889… .
```
The upper bound is Shannon’s surviving-word count at m−1, since deleting the last even step is injective into that set. For the lower bound, count all (k−1)-token prefixes with q−j total ones. At least 1/(k−1) of the words are surviving: cyclic shifts partition the set into orbits of size at most k−1 and each orbit has a survivor. For Shannon's tilted 0,1,2 distribution with masses r^l/G, q−j−(k−1)E[J] stays bounded, uniformly in θ. The span-one local central limit theorem gives Θ(m^(−1/2)); undoing the tilt contributes Θ(ρ^m) because q−αm stays bounded. This proves the lower bound; it does not assert a constant prefactor for a class. The first-111 counts are M_(m−3), by appending 111 to any surviving complete-token prefix, so are also of that order at all sufficiently large m. In particular the triple exit can coexist at the same epoch with either or both even exit types, but it is the only large-seed race exit outside the Beatty support.

The coefficient count through m is exactly reproducible by keeping counters keyed by (odd count q, trailing odd run j), appending both bits, routing a third odd to the triple tally, and otherwise sending a prefix to the relevant even exit tally iff 3^q<2^m. The following are from the exact integer recurrence; every support and closing-token case was checked through depth 128.

| m | 0-exit | 10-exit | 111-exit |
| ---: | ---: | ---: | ---: |
| 8 | 0 | 1 | 0 |
| 20 | 4 | 0 | 3 |
| 40 | 174 | 164 | 49 |
| 80 | 1760893 | 0 | 774955 |
| 128 | 0 | 0 | 96519282172 |

Euler’s proof bounds the difference in the marked first-hit verdict on either signed rail by exceptional seeds n≤C m^A; it establishes pointwise agreement through the first terminating step, so the last-token label transfers as well. Each class is a set of residue cylinders mod 2^m. Its size among positive seeds up to X is therefore (X/2^m)D_j(m)+O(D_j(m)+m^A) on either rail. For nonempty exit classes and log₂X−m→∞ this is a relative o(1) error; outside support there are no such exits above the polynomial threshold. Nothing here supplies a later crossing once 111 wins, nor proves Collatz.
