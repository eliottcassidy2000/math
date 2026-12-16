# Uniform growing-depth transfer for the Collatz coefficient race

The [sharp coefficient-race tail](https://github.com/eliottcassidy2000/math/blob/c2aa68031a65e4cbaeb227b985c63bcadc6c6ce3/research/collatz-first-hit-coefficient-race-polynomial-tail-and-phase.md) counts the undecided parity cylinders through depth m. Its fixed-depth density statement can be made uniform almost up to the full binary address budget. On both signed shortcut rails there are absolute constants C,A such that for **each seed n > C m^A** the actual first-drop/first-111 verdict through depth m is exactly the coefficient verdict of its length-m parity word.

In particular, let C_m be the exact number of surviving coefficient words and let U_s(X,m) count seeds 1≤n≤X with neither event through depth m on the s-rail. Then
```
 U_s(X,m) = (X/2^m) C_m + O(C_m + m^A).
```
For every growing integer m with log₂X−m→∞, the right-hand error is little-o of the main term. Thus the sharp polynomial factor and the irrational rounding phase remain valid on actual seed counts in this joint limit, not just after first fixing m.

## The finite time error is only polynomial

Write the prefix map as T_s^i(n)=a_i(n+s B_i), with a_i=3^{q_i}/2^i and q_i the number of odd steps through i. The exact increment to B is zero at an even step and 1/(3a_(i−1)) at an odd step, by dividing the affine composition by the new leading coefficient. Before the first coefficient drop every a_j≥1, so at every time through that first drop B_i≤i/3. This uses the marked first crossing; after it, no bound on these reciprocals is needed.

By [Baker–Wüstholz's lower bound for linear forms in logarithms](https://geodesic.mathdoc.fr/item/JRAM_1993__442_153550/), there are absolute c,K>0 such that |q_i log 3−i log 2|≥c m^(−K) for 1≤i≤m. The form is nonzero by unique factorization; the case q_i=0 is immediate. If a_i>1, then 1−1/a_i≥c' m^(−K); if a_i<1, then 1/a_i−1≥c' m^(−K). Thus n>C m^(K+1) makes n(1−1/a_i)+s B_i have the same strict sign as a_i−1 through the first drop, on either rail. The first 111 is read literally from the parity word. This proves the pointwise finite-depth agreement.

Each word labels exactly one residue class modulo 2^m. In [1,X] count the classes by X/2^m with a rounding error of at most one per surviving class. The starts below the polynomial threshold contribute at most O(m^A) to the transfer, without any hypothesis on their behavior. In the asserted regime 2^m/X→0. The other relative error satisfies m^A/(X C_m/2^m)=O(m^(A+3/2)/ρ^m) because X≥2^m eventually and the linked theorem gives C_m≫ρ^m/m^(3/2). This tends to zero.

The statement is finite-time and does not control what happens after the race has terminated on 111. It is not a pointwise Collatz descent theorem.
