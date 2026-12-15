# A two-arc K4 read, dyadic toothpicks, and the signed return threshold

Three exact additions to the marked matching line: a four-class tournament gate, a toothpick subsequence realized by literal Hamilton-path increments, and the minimal noisy read of the alternating partner signal. The old [Rule 90 marked four-state atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/rule90-four-state-overlap-gram.md) supplies the distinction between keeping a Boolean value and keeping the collision behind it.

## The four-class K4 gate

Vary two prescribed arcs independently in a labeled four-vertex tournament. The four settings give all four isomorphism types **exactly** when the two arcs are disjoint and an odd number of the four fixed cross-arcs points from the first pair to the second. For each of the three disjoint pairs, eight of sixteen backgrounds work; none of the twelve meeting pairs works. Exact Hamilton-path-count multisets for the sixteen backgrounds:
```
disjoint: 1111 (2), 1155 (4), 1335 (8), 5555 (2);
meeting:  1113 (4), 1135 (4), 1355 (4), 3555 (4).
```
The four score multisets distinguish the four isotypes, including the two separate types with three paths. For example vary 01,23; fix 02 forward and 03,12,13 backward. Settings 00,10,01,11 (forward=1) give score strings 1113,0123,1122,0222 and path counts 3,1,5,3. Thus the two-bit chart remembers the two distinguishable 3's, although a Hamilton count cannot distinguish them. Its count is 3−2b₁+2b₂, i.e. the odd XOR shell is visible but the collision between 00 and 11 needs the isotype itself. This is an exact two-bit container, not an assertion that the return walk is a K4 random walk.

Replay for the gate: enumerate the six bits of the arc list 01,02,03,12,13,23. For any chosen two arc positions set their bits to zero in each of the sixteen fixed backgrounds, then OR in the four assignments. Count a path by the product of its three directed-edge indicators over the 24 orderings. Record sorted outdegree strings as above and, for disjoint arcs, count the four directed edges out of their first pair. This gives all 240 background cases. Distinct degree strings are exactly the four tournament isotypes at size four.

## An exact toothpick line and a signed near-100 test

Start with the transitive tournament on [n]. Reverse 1→j to j→1 for a marked set B⊆{3,…,n}. Its Hamilton path count is
```
H(B)=1+sum_{j∈B}2^(j−2)
      −sum_{l,j∈B; l<j}2^(j−l−1)−#{j:j,j+1∈B}.
```
The increasing path contributes one. Every other Hamilton path uses exactly one reversed edge j→1 (no two can lead to vertex 1 in the same path). Before it, choose an arbitrary subset of 2,…,j−1 in increasing order; this fixes the increasing suffix after 1. Exclude a suffix beginning with a reversed l<j: that forces all 2,…,l−1 into the prefix and leaves 2^(j−l−1) choices. Exclude a suffix beginning with reversed j+1: this forces one choice. These disjoint exclusions prove the formula.

In particular mark j=3,5,7,… in increasing order. The a-th addition, at j=3+2a with a≥0, increases H by
```
2·4^a − (1/2) sum_{i=1}^a 4^i = (4^(a+1)+2)/3 = 2 T(2^a).
```
Here T(n) is the cumulative ordinary toothpick count A139250, with T(2^a)=(2·4^a+1)/3 by [Applegate–Pol–Sloane](https://arxiv.org/abs/1004.3036), also used in the [old toothpick/chirality study](https://github.com/eliottcassidy2000/math/commit/e4a5f86d363681e49bbc0bcec921c9142142003b). Thus the dyadic toothpick count is literally half the increment along one family of tournament switches, not a visual analogy; the path counts after b marked switches are (4^(b+1)+6b+5)/9. More generally constant spacing d≥2 gives increment `((3q−4)q^a+q)/(2(q−1))`, q=2^d, by the same geometric sum. It agrees with the actual toothpick sequence only in the stated dyadic specialization.

For reproducibility encode j=i+3 by b_i in {0,1}; set P=0,H=1,l=0 initially. The recursion is `H+=b_i(2^(i+1)−P−l); P=2P+b_i; l=b_i`. Every largest reversed j contributes at least 2^(j−3) when appended: the earlier powers total at most 2^(j−3)−1 and adjacency costs at most one. Hence the finite checks do not depend on ambient n, as trailing unflipped labels do not change the formula. In this family the exact counts in [95,105] are 95,97,99,103, with B={7,8},{5,7,8},{3,9},{3,5,6,9}. Thus the two odd neighbors of 100 behave differently: 99 occurs, 101 does not. At 19 a witness is B={4,6}; 163 does not occur in the family (check j≤10). The count formula was also checked independently by subset-path dynamic programming for all 508 stars across sizes 3 through 9. These are real value checks for a family, not obstructions or solutions to Chan–Pak itself. In particular the [joint all-primes-below-100 +2 address](https://github.com/eliottcassidy2000/math/blob/e4d42b60853a410cc9c4f3b4070880ff088c158c/05-knowledge/results/ramanujan_chanpak_all_primes_below_100_joint_lifts_20261211.md) concerns residue placement, not this integer-value window.

## Crossing arcs fill the missing values around 100

Take a transitive order and reverse just a→b and c→d, with a<c<b<d. Put u=c−a−1, v=b−c−1, w=d−b−1. The count is exactly
```
1+2^(u+v+1)+2^(v+w+1)+2^(u+w+1)3^v−[w=0]2^u−[u=0]2^w.
```
With one reversal, any subset of sites strictly between its endpoints can occur before the backward transition, with the rest after. Exclude paths using the other forbidden forward edge consecutively. For b→a alone, c→d can be consecutive only when w=0, in which case all v overlap sites must occur before b and there are 2^u choices. The symmetric correction is [u=0]2^w. With both reversals each ordering gives two placements at each of the u+w exterior sites and three at each of the v overlap sites, among the three increasing runs. Add the increasing path. Independent subset DP matched the formula for all 126 crossing choices on nine vertices.

At zero-based endpoints (a,c,b,d)=(0,2,3,8) the crossing pair gives 101 paths, and (0,2,5,7) gives 105. The single-head family gives 107 using B={6,7,8}. Thus the two families together give **every odd from 95 to 107**, all on nine vertices (pad smaller orders by an ordered chain of universal sources). The lack of 101 in one recursive chart is a coordinate obstruction, not a Chan–Pak gap. This is different from the [matching-toggle parity identity](https://github.com/eliottcassidy2000/math/blob/8eb432705fd8ffbd9d38b066d11bf60ea511c7ff/research/tournament-two-arc-rainbow-and-even-path-fourier-clock.md): an equality of parity averages does not force all constructions into one chart.

## Lag parity is the missing bit of the optimal partner read

In the [exact nine-clock return law](https://github.com/eliottcassidy2000/math/blob/f03d960be8f102ba4824e4b5216936c41bc34be7/research/paley-nine-mixed-excursion-exact-partner-return.md), the number l of mixed states has l≥1 and weights (1/3)(2/3)^(l−1), once the excursion enters mixed. A fixed original partner's survival probability differs from its uniform reference by (1/3)(−1/2)^(l−1). For each l this one partner bit sees the whole gap. Thus retaining just **lag parity and that partner bit** sees the whole duration-and-permutation TV distance 1/6. The signed masses at odd and even l are respectively +1/8 and −1/24. Forgetting duration leaves TV 1/12; reversing the contrast gives −1/12 as a *signed bias*, with no zeta-regularization claim. Among deterministic summaries of l, exact preservation of the full TV is equivalent to never putting positive- and negative-sign l values in the same nonempty cell, by the triangle equality criterion. One bit about l is therefore necessary and sufficient.

For independent binary symmetric errors ε on lag parity and δ on the partner bit, both in [0,1/2], the two signed masses after the parity channel become (3−4ε)/24 and (4ε−1)/24. The partner channel multiplies both by 1−2δ. Hence the exact observed TV is
```
(1−2δ) max{1/12, (1−2ε)/6}.
```
At ε=1/4 the parity bit stops improving detection. The K4 gate can faithfully record the two observed bits, provided it retains isotype instead of just the path count.

The [prime-19 invisible record](https://github.com/eliottcassidy2000/math/blob/4bc10154e380258dcca8eb4bf66b2fc7b29382ef/05-knowledge/results/prime19_record_phase_20261205/README.md) is a separate example where a solvent-looking quotient misses a supported phase. The [CM sign at 19 and 163](https://github.com/eliottcassidy2000/math/blob/c42f14f379eef85a28a30b89f17155387429c78d/05-knowledge/results/ramanujan_heegner7_trivial_cycle_20261006.md) similarly distinguishes the negative real q phase from its absolute size in the j expansion. Neither analogy identifies the signed partner bias with ζ(−1), nor makes a class-number/π approximation into a tournament enumeration.
