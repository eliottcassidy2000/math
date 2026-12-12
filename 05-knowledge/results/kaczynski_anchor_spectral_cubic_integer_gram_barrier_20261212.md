# Integer two-step statistics already have a cubic spectral-core obstruction

[Euler's planted-clique example](euler_quartet_spectral_core_product_obstruction_20261212.md) rules out an exponent beyond 1/2 for actual near-sharp guard graphs; the [spectral-core construction](kaczynski_quartet_anchor_induced_spectral_core_20261212.md) achieves 1/3. This note locates what would have to change in that proof. **From the two-step L1 error alone, even with integer entries 0,1,2 off the diagonal, exact regular row sums and a positive Gram, the exponent 1/3 is sharp.** The construction fails an explicit square-root trace test for simple graphs. Thus this is not a lower bound at exponent 1/3 for actual anchor graphs.

## A signed block defect that is still an integer positive Gram

Take even integers q tending to infinity, and set

    r=q^4, n=r²−r+1, k=q^6, g=q, s=gk=q^7.

Choose g disjoint k-label blocks, with union S. In each block choose a balanced sign vector b_j with entries +1 and −1 on its own labels and 0 elsewhere. Match plus labels to minus labels within each block; let P be the adjacency matrix of those matchings, zero outside S. Write D for the diagonal matrix with diagonal r−2 on S and r−1 elsewhere. Define

    Q = J + D + P + sum_j b_j b_j^T.

The diagonal is exactly r. Off the diagonal the values are 0, 1, 2: within a block the opposite-sign entries start at zero and the matching raises just one per row to one; the same-sign entries are two. Since each b_j is balanced, Q has exact constant row sum n+r−1=r². The matrix is positive definite, since D+P is at least (r−3)I and the other summands are positive semidefinite.

There are g independent block modes: Q b_j=(k+r−3)b_j. The entrywise error against the usual constant pair count is

    ||Q−J||_entry,1 = n(r−1) + g k(k−1) − s = Theta(n²/q³).

Thus set Delta to the relative error ||Q−J||_entry,1/n²; it is Theta(q^−3). The principal positive square root A=Q^(1/2) is symmetric and obeys A1=r1. On the g block modes its eigenvalue is sqrt(k+r−3)=(1+o(1))r/q.

## No spectral core can beat the cube-root trade in this class

Delete fewer than s/4 labels, and compress to the others. At least g/2 of the blocks retain at least k/2 labels. The restrictions of their b_j to the retained labels are orthogonal because their supports are disjoint. For x in their span (extended by zero on the deleted labels), its quadratic form in A is at least

    sqrt(k+r−3) sum_j |<x,b_j>|²/k
      >= (1/2)sqrt(k+r−3)||x||².

The first inequality uses the original eigenvectors and positivity of A on the remaining modes. Hence subtracting any rank-one center still leaves a mode of that size, by choosing x orthogonal to the range of the center. Both deletion threshold s/(4n) and relative residual size 1/q are Theta(Delta^(1/3)). This shows why a proof using only the positive two-step matrix, its diagonal, integer off-diagonals, row sums and entrywise error cannot improve the general spectral-core estimate.

## The missing first-step constraint is exact, not cosmetic

In fact Q cannot equal B² for **any loopless integral symmetric matrix** B, in particular not for an anchor adjacency. To see this, first diagonalize D+P: it has eigenvalue r−1 outside S and on the plus spaces of its two-point blocks, and r−3 on the minus spaces. The constant vector is in the first sector, and the b_j are in the second. The additions J and sum b_j b_j^T shift just the constant vector and the g displayed modes. Hence the only eigenvalues of Q are

    r² (simple), r−1, r−3, k+r−3.

The last three are nonsquares (15 or 13 modulo 16, since q is even). If an integral symmetric B squared to Q, each of its nonintegral eigenvalues would come in a plus/minus pair with the same multiplicity: its minimal polynomial x²−lambda is irreducible over Q and the characteristic polynomial of B is rational. Thus those sectors contribute exactly zero trace. The single r² sector contributes either r or −r, contradicting the zero trace of a loopless matrix. This leaves the actual-graph interval between 1/3 and 1/2 open; it identifies a concrete extra constraint that a sharper proof can exploit.

For comparison, nonnegativity and exact regularity at the *first* step alone are also insufficient if one drops the integer condition: with a unit balanced vector u on a proportion t of labels, the dense weighted matrix (r/n)J+tr uu^T is nonnegative, regular, and has relative square error of order t^3 but a mode tr. The two examples satisfy different relaxations; neither is a guarded packing.
