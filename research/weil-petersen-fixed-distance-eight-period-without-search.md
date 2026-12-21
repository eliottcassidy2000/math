# Why the six-name fixed read budget repeats every eight distances

**Theorem.** In the six-name *pair query* model without unknown calibration, write the required Hamming distance as D=8q+r, 0≤r<8. The exact fixed budget is
`15q + b[r]`, where `b=[0,4,5,7,8,11,12,14]`.
This holds for unbounded physical copies, and for the genuine Petersen range D≤24 with three physical copies. It explains the periodicity in [Cauchy's mixed-error/erasure census](https://github.com/eliottcassidy2000/math/blob/6ae5812a95905484c624a5f44f19916d3dc742eb/research/cauchy-petersen-slab-full-mixed-error-erasure-fixed-profile.md) without a search over banks. As usual, one takes D=2e+s+1 for e errors and s erasures.

## The excess-parity certificate

A query with its two names separates eight of the fifteen pairs of inputs. A bank of N queries therefore satisfies 8N≥15D. Write d_ij=D+x_ij, with x_ij≥0, and put x_i=sum_j x_ij, X=sum_{i<j} x_ij=8N−15D. If w_ij is the query multiplicity and h_i its degree, then
`sum_j d_ij=2N+2h_i` and `2w_ij=h_i+h_j−d_ij`. Consequently
`w_ij=2D−N+(x_i+x_j−2x_ij)/4`.
In particular x_i≡D (mod 2). Define the two shores by the bits t_i=(x_i−(D mod 2))/2 mod 2. Then x_ij is odd precisely if D+t_i+t_j is odd.

Only four residue classes need an improvement to the averaging bound:
* **r=1.** The candidate extra costs 2 or 3 give X=1 or 9. For odd D at least six excesses are odd (within a balanced split). For X=9 the number of odd excesses is itself odd, so it must be seven (the split 2+4); the all-on-one-shore possibility costs fifteen. Seven units are the base within-shore indicators, leaving just one doubled edge. Before adding it, the row sums are 1 on the two-name shore and 3 on the four-name shore. The shore labels require either precisely those residues mod 4, or precisely their complements. A doubled edge flips exactly two row residues, doing neither.
* **r=2.** The candidate at extra cost 4 gives X=2. A nontrivial cut has at least five edges, so the two shore bits are constant. All excesses are even; a doubled edge gives two row residues 2 and four residues 0, contradicting constant bits.
* **r=3,5.** The first candidate gives X=3 or 5, respectively. Both are below the six odd excesses required for odd D.

The other four residue classes meet the averaging bound.

## Small witnesses and lift

Adjoin q complete K6 layers to a simple base bank. Each adds fifteen queries and eight to every distance. Base banks in order r=0 through 7 are:
0. Empty.
1. Four-edge star and one isolated vertex.
2. Five-edge star.
3. K2,4 with one edge removed.
4. K2,4.
5. K6 minus a disjoint triangle and edge.
6. K6 minus a triangle.
7. K6 minus one edge.

The minimum distances of these eight banks are exactly their indexed r. For the complements in rows 5–7, the maximum number of removed queries separating any pair is respectively 3, 2 and 1. All base multiplicities are at most one, so the lift respects the three-copy cap throughout D≤24. The full bank has distance 24; a fixed bank with more damage is impossible.

## Why the signed recurrence is different

With a hidden global sign one also requires d_ij≤N−D. Work from the upper wall instead: take y_ij=N−D−d_ij. Then sum y_ij=7N−15D, and
`w_ij=N−2D−(y_i+y_j−2y_ij)/4`.
A complete layer now translates the upper deficits without change when D increases by seven, not eight. For N=15q+b and D=7q+r the deficit total is 7b−15r, independent of q. All the signed constraints reduce to nonnegative integral deficits, the congruence y_i+y_j−2y_ij≡0 mod 4, plus the moving bounds 0≤w_ij≤cap and y_ij≤N−2D. In the abstract unlimited-copy model, for fixed r,b these last bounds eventually become automatic. Thus the eventual signed optimum is exactly affine periodic with step (7,15): the finite pool to compare is given by the interval between the averaging lower bound and any fixed simple base construction (e.g. r additional complete layers). This does not claim every finite signed minimizer peels off a uniform layer.

The eventual constants can also be read without enumeration. Put Y=sum y_ij. Summing the row congruence shows y_i≡Y (mod 2), so the same shore rule applies with Y in place of D. For even Y, the only forbidden value is 2: zero works, 4 is one edge of weight four, and 6 is a triangle with weights two. Adding a weight-four edge preserves every congruence, so these realize all even Y≥4. For odd Y, the first possible value is 7 (unit weights on K2 and K4); 9 is impossible by the previous residue argument. Values 11 and 13 come from adding respectively the weight-four edge or weight-two triangle to 7. Then adding weight-four edges gives all odd Y≥11. Hence for D=7q+r, 0≤r<7, the eventual constants in the signed model are exactly **[0,3,6,7,10,13,14]**, by taking the least b for which 7b−15r is an allowed Y. This is an exact lower bound at all q; for sufficiently large q the nonnegativity and lower-distance inequalities hold for the displayed bounded-deficit witnesses. For example q≥16 suffices uniformly, since the largest chosen Y is sixteen, every y_ij≤Y, and the row deductions in w_ij are at most Y/4.

This is a six-name effect, separate from [Hadamard’s many-name bipartite remainders](https://github.com/eliottcassidy2000/math/blob/4dfc682ca09fb50fa33a4886765df1e7fcc32681/research/hadamard-hypersimplex-pair-only-two-error-all-orders.md) and from [even-pool codes](https://github.com/eliottcassidy2000/math/blob/e2a43c6cd3aab6973162664623bdae67fdb2be05/research/riemann-odd-slab-even-pool-physical-read-budgets.md). The even-pool XOR test is a constraint on which columns are legal; the excess-parity condition is a constraint on distances in the much narrower two-name bank. The [rook erasure chart](https://github.com/eliottcassidy2000/math/blob/83020551f8208bdc3c333edbd2845936e9ffeb64/research/weil-petersen-erasure-two-readout-models.md) gives another instance where deficits are controlled by labeled incidence rather than the total number of reads.
