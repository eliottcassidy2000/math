# Repeated-shore hexagons give 1,768 depth-six Moore ties

Conditional on a degree-57 Moore graph. The sixth moment improves the [fifth-moment 40-shore bank](https://github.com/eliottcassidy2000/math/blob/49bd343d2f83ae3c33c0c828552584747e196e02/research/gauss-moore-40-shore-protected-hall-1781-ties.md). Its obstacle is that hexagons, unlike pentagons, can repeat a shore. Here the first two repeat statistics are exact.

## Hexagons with repeated opposite shores

Use the full leaf adjacency B on 3192 vertices, and let K be the block diagonal all-ones matrix on its 57 shores. The Moore condition gives B²+B−56I=J−K: nonadjacent leaves in different shores have exactly one common leaf; two leaves in the same shore already have their common center. Also BJ=56J and BK=J−K. Multiplication gives B³=54J+2K+57B−56I. In particular distinct same-shore vertices x,y have exactly 56 three-step paths. Their first interior vertices are all distinct (otherwise there would be two common neighbors of a first interior vertex and y), and likewise their second interior vertices. No first interior vertex is a second interior vertex of another path, since x,y have no common leaf neighbor. Thus any two paths give a hexagon. Moreover the 56 paths give a permutation π from the shore of the first interior vertex to the shore of the second, on the 56 shores other than x,y's shore. It has no fixed point.

Let r be the number of repeated opposite shore pairs in a hexagon, from zero to three; only opposite pairs can repeat. Over all unrooted hexagons write M_j=Σ binom(r,j). Then:
- M_0=2,389,839,760. The full leaf spectrum 56¹, (−1)⁵⁶, 7¹⁶⁷², (−8)¹⁴⁶³ gives tr B⁶=31,421,205,312. Subtract the tree walks 3192·(5·56³−6·56²+2·56) and divide by 12. In girth five, a length-six closed walk with no simple hexagon reduces by backtracking, since a five-cycle cannot be completed with one additional step. The tree term follows from the five Dyck patterns of length six (three factors of d, d−1 or their products).
- M_1=57·binom(56,2)·binom(56,2)=135,181,200 by choosing the named opposite pair x,y and its two distinct paths.
- For given x,y, two paths indexed by first shores i,j have an *additional* repeat for each of π(i)=j and π(j)=i. Over unordered path pairs the total is exactly 56. Counting a hexagon with r repeats gives r(r−1); hence M_2=57·binom(56,2)·56/2=2,457,840.
- M_3≤M_2/3=819,280.

## Sixth-moment upper bound and matching

An r-repeat hexagon survives a random 40-shore restriction with probability f(r)=(40)_(6−r)/(57)_(6−r), with falling factorials. Newton expansion gives expected hexagon count Σ M_j Δ^j f(0). The differences on denominator (57)_6 are
    2763633600, 1342336320, 596593920, 241862400.
In particular the upper bound on M_3 can be substituted in the positive final term.

For the bank of n=2240 leaves and degree d=39, use raw traces n,0,nd,0,nd(2d−1), 530893440·(40)_5/(57)_5 in expectation, and for the sixth trace the upper bound n(5d³−6d²+2d)+12 Σ M_j Δ^j f(0). Subtract the branch-constant sector (39 once and −1 thirty-nine times) throughout. The integer polynomial
    q(x)=249x³+1794x²−3417x−17790
gives the expected upper trace of q² divided by q(7)² at most
    343750897531279971532800 / 452518901574795095040 < 760.
Indeed only the sixth coefficient uses an inequality and it is 249²>0. Therefore some bank has at most 759 supported-kernel dimensions and needs at most 759 basis pins.

Reserve one of the 17 untouched shores. The [centered Hall bound](https://github.com/eliottcassidy2000/math/blob/5af6c8625f5b9799526b2234aca71712a3639aa4/research/littlewood-moore-forty-shore-hybrid-1785-ties.md) is 256w/(225/4+(640−225/4)w/2240) and strictly exceeds w for 1≤w≤759; at the upper endpoint it is greater than 764. Thus all pins can be matched using just the 16 allowed shores. Reparenting and the reserved-center cut test give nonzero flow on all surviving edges, with no redundant pins or exceptional orientations. There are at most 3249−2240+759 = **1768** ties at depth six, 38 above 1730. This is conditional, and it does not assume the far mass-50 equality case.

Hadamard's later [complementary-bank calculation](https://github.com/eliottcassidy2000/math/blob/94166949ac531ab53478bdcff28367c704c1d27d/research/hadamard-moore-sixth-moment-complement-1764-ties.md) prices 17 unselected shores rather than 40 selected ones and improves the bound to 1764. The direct 40-shore derivation here is an independent repeat census and a check on the direction of the moment inequality.
