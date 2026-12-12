# A partition transfer counts two-wing tournament score fibres

**Proved.** For named balanced transitive wings, every fixed-score fibre has an exact transfer whose number of states depends on the surplus P, not on the tournament order. It counts the full distance distribution to the named carousel. For two units sent from one score defect to another, the transfer has five states and gives explicit rational generating functions. The counts grow at exponential base 2.329475547… per intervening position, rather than the Fibonacci base of the one-unit fibre.

This builds on [Hadamard's discrepancy-DAG bijection and one-unit formula](hadamard_two_wing_score_fibres_fibonacci_20261212.md), not on an independence approximation for several paths. Counts are labelled and conditional on the named ordered wings.

## The two partitions

In the balanced case the potential order alternates wings. Process vertices in descending potential order. A discrepancy arc runs from a processed vertex to a later vertex of the opposite wing. The prescribed deviation δ at a vertex is inflow minus outflow. When processing it, choose its incoming tails among processed vertices with nonzero unfinished outflow; there may be at most one arc from each selected tail. If k tails are chosen, declare an outflow quota k−δ for the current vertex. A negative quota is impossible. Each eligible arc can be used only once, and the selected tails' quotas drop by one.

Across a cut, the total unfinished quota is fixed by the score data: w=−Σδ over this prefix. In a valid board it satisfies 0≤w≤P. Retain separately in each wing a partition of the unfinished quotas by vertex. If there are m_j opposite-wing vertices with quota j, choosing s_j of them contributes a multiplicity Π binom(m_j,s_j). Decrease those parts by one, deleting zeros, then add the current positive quota to its wing. Multiply by z^k to record the newly completed arcs. The initial and final states are empty.

This is exact for labelled boards. The actual vertices are distinct, but all future eligibility between a processed tail and an unprocessed head depends only on the two wings, so grouping tails of the same quota loses no count. There are at most Σ_{a+b=w}p(a)p(b) states at cut weight w, with p(.) the partition function and p(0)=1. Recording only the total quota in each wing is insufficient: a single tail with two unfinished arcs cannot supply two incoming arcs to the same head, whereas two tails can.

## The first interaction: two units between two vertices

Put δ=−2 at one vertex, +2 at a later vertex, and zero elsewhere. Every position outside the terminal interval is forced to act trivially, because w=0. Start in wing A at the negative terminal; the symmetric B case is the same. Number the five middle states as
```
A₂, AA, AB, B₂, BB
```
where A₂ means one A vertex with two outstanding, and AA means two A vertices with one each. Use column vectors. The neutral A step and the neutral B step obtained by swapping A,B are
```
A(z) = [1 0 0 0 z²]       B(z) = [1  0  0  0 0]
       [0 1 z 0 0 ]              [0  1  0  0 0]
       [0 0 1 z 2z]              [z 2z  1  0 0]
       [0 0 0 1 0 ]              [0 z²  0  1 0]
       [0 0 0 0 1 ]              [0  0  z  0 1].
```
In the B matrix the A₂ column sends a single chosen incoming to AB, and the AA column either chooses one in two ways or two in one way. This accounts for the distinction between unfinished multiplicity and number of tail vertices. At the sink there must be two distinct opposite-wing tails, and the final step contributes z².

Let M=A(1)B(1). For distance d=2h (h≥1) the sink is in A, the interiors read B(AB)^(h−1), and the count is the BB coordinate of B(1)M^(h−1)e_{A₂}. For d=2h+1 (h≥0) the sink is in B and the count is the AA coordinate of M^h e_{A₂}. Matrix multiplication gives
```
D(x) = det(I−xM) = 1−9x+24x²−27x³+11x⁴−x⁵,
Σ_{h≥1} count(2h) x^h     = (x²−x³+x⁴)/D(x),
Σ_{h≥0} count(2h+1) x^h   = (x−4x²+3x³)/D(x).
```
The first block-period growth constant is the Perron eigenvalue 5.426456324… of M. Its directed support is strongly connected and has self-loops, so both nontrivial terminal sequences use that same growth rate, not a subdominant root. Taking the square root gives 2.329475547… per potential step. In particular the first counts by distance d=1,…,8 are 0,0,1,1,5,8,24,49.

An exhaustive binary replay used every cross mask for the balanced orders 3,5,7,9 (1,052,740 boards total). For source at the top and each available sink it agreed with the displayed coefficients. The transfer proof applies to every ordered score vector and fixed surplus in the balanced setting; extending the same state bound to unequal wings requires accounting for their forced within-wing discrepancies and is not claimed.
