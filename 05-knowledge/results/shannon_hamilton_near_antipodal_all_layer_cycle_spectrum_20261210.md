# Every cycle count in near-antipodal multi-layer domino boards

This combines [the one-layer near-antipodal band](shannon_hamilton_domino_antipodal_run_transfer_20261210.md) with [Gauss's time-split ports](gauss_hamilton_time_split_domino_transfer_20261210.md). It is a result in the balanced-layer three-step Cayley model, not a general Lovász or Chan–Pak theorem.

Fix odd q=2h+1 and a unit residual rotation whose inverse length is l=h−j≥1. Orient the physical circle so that the inverse step is +l. Fix B labeled flexible layers, each a matching of adjacent transpositions. Apply layers 1 through B in chronological order, then the rotation. The total number of swaps is k.

## Localize the noncrossings, then eliminate the dense bit

Give each physical start i the new address (2j+1)i mod q, and each occurrence of its swap a separate chronological layer mark. Let A be the *noncrossing* adjacency graph on swap occurrences. In the new addresses:
- For distinct starting addresses not corresponding to touching physical edges, noncrossing differences are exactly ±1,±3,…,±(2j−1), independent of layers.
- Repeated physical starts in different layers always cross, since the two endpoint sites carry the same port order.
- At touching starts t and t+(2j+1), same layers are forbidden by matching legality; different layers a,b give a noncrossing pair exactly if a<b in chronological order. The three physical sites occur in rotation order with the common site in the middle; one merely checks which middle port comes first. The reflected orientation reverses this convention.

Thus the local symmetric band Q=I+A has fixed width for fixed B,j. The full interlacement adjacency is M=Q+J, where J is all ones. By the [Cohn–Lempel equality](https://www.sciencedirect.com/science/article/pii/0097316572900106) on the time-lifted circle, the number of cycles after all swaps is 1+nullity(M), not only a test for one cycle. The time lift can use all B ports at every site: swapping successors at layer a applies that swap before moving to the next layer. Every circuit meets layer one, so contraction recovers precisely the cycles of the actual permutation.

Over F_2 write n_0=nullity(Q), r_0=k−n_0. Then
    number of cycles = 1+n_0+(r_0 mod 2).
Here is the rank-one proof. For every v, v^T Q v=1^T v because Q is symmetric with unit diagonal. Its radical is therefore in the kernel of the sum functional; in particular choose w with Qw=1. Any solution of (Q+J)v=0 with sum zero is in the original radical. Those with sum one form the coset of w exactly if 1^T w=1. It remains to find that bit. In the nonsingular quotient by the radical, w is the characteristic vector representing self-pairing x↦x^T Q x. Split off unit-norm lines orthogonally until the remaining form is alternating. The alternating summand has even dimension and characteristic vector zero; each unit line contributes one both to dimension and to the self-pairing of the characteristic vector. Hence 1^T w=w^T Qw equals r_0 mod 2. This also proves the identity when the radical is nonzero, since the norm is independent of the representative w.

In particular when k is even, Hamilton is equivalent to invertibility of Q; when k is odd it is impossible. Since Q is symmetric with diagonal one, det Q over F_2 is the parity of *all* matchings of A (monomers allowed). In the determinant expansion any longer permutation cycle cancels against its reversal, while fixed points contribute one. This gives a direct deterministic matching-parity checker rather than determinizing a guessed nonzero kernel witness.

## A rational transfer for the full cycle spectrum

Process the circular start sites in order, reading one subset of layers per site. Forbid shared layer marks on starts at distance 2j+1, which is exactly the physical matching condition. Introduce one binary variable per marked occurrence (or one per layer with unmarked variables forced to zero). An equation of Qx=0 is imposed as soon as all variables in its bounded neighborhood have been introduced.

Store the image V of all feasible prefixes on the active boundary: a window containing the last O(j+1) sites, plus the first such sites for cyclic closure. Every feasible boundary value has the same number 2^d of partial solutions, because it is the projection of a linear space. To add a site, enlarge the boundary by its free coordinates, intersect with the new equations, and then project away the expired coordinates. In the projection, d increases by the dimension of the kernel on the current boundary space. All dimensions lost in the interior are counted once, and the stored boundary V has bounded dimension and hence finitely many possibilities. Closing the circle intersects V with the remaining equations and adds its final dimension to d. Legality windows and parity of k and d require only finite extra flags. Charge a formal cycle weight when d rises and the final factor from 1+(k−nullity Q mod 2) at closure. This gives an exact finite matrix transfer whose generating series is rational in site count, per-layer marks, and cycle weight, for every fixed B,j. Restricting to odd q and coprimality with 2j+1 is a periodic length filter.

## A four-state closed transfer, two layers at the antipodal end

At j=0 and B=2, label masks 0,A,B,X, where X repeats the edge in both layers. Chronological labels are A then B. Noncrossings form disjoint pairs, one for each adjacent A,B pattern in the positive-address direction. Write m for their number. The associated Q has rank k−m, so the full cycle count is
    1+m+((k−m) mod 2).
This is a different grammar from the unit-wrap AB repair grammar: here the chronological AB pattern must be *absent* for Hamilton, and then the total number of swap occurrences must be even.

The transfer Z_q(a,b,v)=tr(T^q) counts the allowed words with layer weights a,b and v per such AB transition. In state order 0,A,B,X the transfer is
    T = [[1,a,b,ab], [1,0,bv,0], [1,a,0,0], [1,0,0,0]].
Each transition weights the arriving state and forbids overlap of the two layer subsets. To obtain the entire cycle-weight polynomial, put Z=Z_q(a,b,y) and Z'=Z_q(−a,−b,−y). The answer is
    y(Z+Z')/2 + y²(Z−Z')/2.
Indeed the sign involution tests the parity of k+m, the same as k−m. Hamilton is the even-degree projection of Z_q(a,b,0). At q=11 the cycle-count histogram for all 39,601 ordered pairs of matchings is
    1:8119, 2:15774, 3:10835, 4:3916, 5:836, 6:110, 7:11.
Directly composing the two matchings and the rotation verifies the local formula on all 46,339 layer pairs at q=5,7,9,11.

The general band and full cycle formula were also checked against the exact port crossings and physical permutations for 1,086,901 configurations across all 17 usable boards with odd 5≤q≤11, 0≤j≤2, B=2 or 3 (three layers through q=9). As a comparison, at q=11 and B=2 the counts by cycles are (13080,19800,6721) for j=1 and (10726,18744,9075,1056) for j=2.
