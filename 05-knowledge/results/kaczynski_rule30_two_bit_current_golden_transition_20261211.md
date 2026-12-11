# The Rule 30 two-bit current is a five-path tournament with a golden transition

2026-12-11. Applies the prime-ending circulation viewpoint to the [dependent first Rule 30 row](hadamard_rule30_biased_dense_row_erasure_markov_clock_20261211.md). This is an exact local-flow result for iid biased input, not a statement about the classical single seed.

Let X be iid Bernoulli(p), q=1−p, and let Z_i=X_(i−1) XOR (X_i OR X_(i+1)). Read nonoverlapping two-bit cells C_i=(Z_(2i),Z_(2i+1)) and order their four labels as 00,01,10,11. For different labels a,b define the stationary signed current
```
J_ab = P(C_i=a,C_(i+1)=b)−P(C_i=b,C_(i+1)=a).
```
The current is divergence-free exactly. In pair order 01,02,03,12,13,23 on numeric labels 0,1,2,3, it is
```
p q²(p−q) · (−q², q, −pq, −p(2q+p), 1−2q², −(p−q²)).
```
For 0<p<1, all six entries are nonzero except at p=1/2, p=1−1/sqrt(2), and p=(3−sqrt(5))/2. At the first all currents vanish. At the second exactly edge 13 ties, and at the golden point exactly edge 23 ties. Away from these exceptions the sign tournament is strongly connected and always has exactly **five Hamiltonian paths**. The two isolated edge flips below 1/2 are therefore rearrangements of labeled relational flow, not changes of tournament isomorphism type. The drift-zero input p=1−1/sqrt(2) is still visibly directional even in this two-bit readout.

## Six-input exact calculation

For each four-output word choose its two unseen terminal input bits, then solve backwards from the right using left permutativity. There are exactly four preimages, with the following resulting differences in their weight enumerators; the column j denotes the coefficient of p^j q^(6−j):
```
edge  j=1  2  3  4
01      1 −1  0  0
02     −1  0  1  0
03      0  1 −1  0
12      0  2 −1 −1
13      1 −3  1  1
23     −1  2  0 −1
```
All other columns are zero. To reproduce one row, form the output words by concatenating the two cell labels in both orders and apply X_(i−1)=Z_i XOR (X_i OR X_(i+1)) at each of their four positions. Factoring the table with p+q=1 gives the display. Conservation also gives row sums zero since stationary outgoing and incoming marginals coincide. Indeed on a four-state balanced graph the three currents within labels 1,2,3 determine the three currents incident to label 0; here every nonzero eigenvalue of the skew current is one of ±i sqrt(sum_(a<b) J_ab²), by the rank-two skew form on the sum-zero subspace.

For p in the four intervals separated by the two isolated ties and 1/2, the labeled outdegrees are respectively (2,2,1,1), (2,1,1,2), (2,1,2,1), and (1,2,1,2). Each is the unique strong four-vertex tournament (one may display a directed 4-cycle from any of the sign lists); direct counting in that tournament gives five paths. Explicitly the first interval has arcs 0→1,2→0,0→3,1→2,1→3,3→2, with valid paths 0132, 1203, 1320, 2013, 3201.

Ordinary stationary time reversal of individual bits differs from cell exchange. It first becomes visible at length four: every stationary binary triple law is reversal symmetric by equality of the two-bit marginals. Using the same six-input calculation, the only nonzero reversal pairs with smaller word written first are
```
0010 vs 0100 : +p²q³(p−q)
0011 vs 1100 : −p²q³(p−q)
0101 vs 1010 : +p²q³(p−q)
1011 vs 1101 : +p²q³(p−q).
```
Thus the length-four time-reversal total variation is 4p²q³|p−q| and is strictly positive at the dependent critical bias. This distinguishes temporal direction from the drift and variance, which are second-moment and lower-order reads.
