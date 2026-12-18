# The Petersen mild pair-only cut budget at every distance

In [the six-coordinate balance frontier](./riemann-petersen-xor-balance-pareto-frontier.md), disallow singleton copies and 3–7 splits: each new report XORs a pair, of split 4–6. Repetition is allowed and faults hit individual reports. For target distance D≥2, write D−2=8h+r with 0≤r<8. The exact number of appended pair reports is

`15h + [0,4,5,7,8,11,12,14][r]`.

The pair-bank distance at a support is its cut in the six-coordinate multigraph. Every two- and four-set occurs as a difference; the cut of a four-set equals that of its complementary pair, so the two-set demand t=D−2 dominates. The problem is precisely to minimize W edges subject to every two-site cut having size at least t. In particular the pair-only optimum at distance five is seven and the one at distance six is eight. This does not optimize banks that can reread the fair singletons.

## Lower bounds

Set s_ij=deg(i)+deg(j)−2m_ij−t≥0 and σ_i=Σ_{j≠i}s_ij. Summing gives E=Σ s_ij=8W−15t, and row summation gives deg(i)=(5t−2W+σ_i)/2. In particular W≥ceil(15t/8). At that rounded bound E=r. The rule s_ij≡deg(i)+deg(j)−t (mod 2) restricts how that small slack can be spent. The number of odd degrees is even.

- For odd t, at least seven pair slacks are odd: these are the pairs of equal degree parity, with minimum attained at the 2|4 split. Thus r=1,3,5 cannot attain rounding.
- For r=1, even one extra report is impossible. It gives E=9, forcing the 2|4 partition and seven baseline slack units (one on each internal pair). The other two units have to go onto one pair to preserve the required parities. Baseline row slacks are 1 on the smaller shore, 3 on the larger. By the degree formula these induce exactly the prescribed bipartition into parity classes (up to globally swapping even and odd). Adding two units to one pair flips the degree parity at its two ends only. That cannot preserve this partition, contradiction.
- For r=2 at rounding, E=2. A mixed parity partition would require at least eight odd cross-pair slacks (even t), impossible. For a uniform parity partition all slacks are even, hence one pair gets the two units. The degree formula again flips parity only at its endpoints, contradiction.

The remaining residue classes already meet their lower bound by construction.

## Upper bounds

Each full copy of K6 adds fifteen reports and eight cut edges at every two-set, so it suffices to give the eight base graphs at t=r. They are, in residue order:

0. Empty graph.
1. Four-leaf star and one isolated site.
2. Five-cycle and one isolated site.
3. K_{2,4} minus one edge.
4. K_{2,4}.
5. K6 minus the disjoint union of a four-vertex path and an edge. That removed graph crosses any two-cut at most three times: its two degree-two vertices are adjacent.
6. A triangle with every edge to the other three sites, which are independent.
7. K6 minus one edge.

The six- and seven-cut graphs share a shore recipe with the old pinned partition: the six-cut witness has degrees 5 and 3, and the seven-cut witness has degrees 4 and 5. The 8-step period comes from K6's literal pair cuts, rather than from the Petersen graph on the ten rows. On the code side, this is a restricted observer calculation, not a gluing or conjecture claim.
