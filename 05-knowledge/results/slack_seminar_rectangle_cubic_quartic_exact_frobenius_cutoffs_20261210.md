# Coupled rectangle powers 3 and 4: exact anisotropic Frobenius cutoffs

Let \(G=1+X+Y-XY\), and count nonzero monomials of nonzero Laurent multiples \(P=G^k H\). For \(k=3,4\) the characteristic-zero minima are respectively **16 and 21**. In characteristic \(p>k\), those same minima apply as long as **either** output exponent width is \(<p\), with no condition on the other width. If both widths are allowed to reach \(p\), the minimum drops directly to 4. Thus on a rectangular input aperture \([0,R_x]\times[0,R_y]\), there is no intermediate tier: the distance is 4 exactly when \(R_x,R_y\ge p-k\), and otherwise is 16 or 21.

This combines Kaczynski's [simplex valuation staircase](slack_seminar_simplex_powers_exact_distance_and_frobenius_window_20261210.md) with the two transverse directions of the [square-power cutoff](slack_seminar_rectangle_two_axis_frobenius_cutoff_20261210.md). The two staircases now run in opposite directions on the *same* list of coefficient rows. The one apparent gap for cubes is closed by retaining the even/odd split of a row.

## Opposite staircases

Translate the support to have nonnegative exponents and, by symmetry, take the narrow axis to be \(X\). Write \(P=\sum_{i=0}^{L-1} C_i(X)Y^{n_i}\) with strictly increasing \(n_i\). Put \(r=-(1+X)/(1-X)\). The \(k\) Euler derivative identities at \(Y=r\) are \(\sum_i n_i^j C_i r^{n_i}=0\) for \(0\le j<k\). At \(X=-1\) the valuation of \(r\) is \(+1\), and at \(X=1\) it is \(-1\). At either place, the minimum among the summands' valuations (before the factors \(n_i^j\)) is attained at least \(k+1\) times: divide by the least uniformizer power, then use the square Vandermonde on the minimal rows. In characteristic \(p\) the exponents of these particular rows are distinct modulo \(p\) even when the \(Y\) width is unrestricted. Indeed, a tie makes the difference of their \(n_i\) equal up to sign to a difference of \(X\)-valuations of two nonzero coefficient rows; all those valuations are in \([0,p-1]\).

In particular \(L\ge k+1\). At the positive-valuation place, the minimum is at least \(n_k\), since the largest of any \(k+1\) exponent levels is at least \(n_k\) and its row valuation is nonnegative. At the other place it is at least \(-n_{L-1-k}\). Thus
\[
v_{-1}(C_i)\ge\max(0,n_k-n_i),\qquad
v_1(C_i)\ge\max(0,n_i-n_{L-1-k}).
\]
A row of multiplicity \(a\) at either place needs at least \(a+1\) terms by the one-variable Vandermonde (row width \(<p\) in positive characteristic). In particular the total is at least
\[
B_k(L)=\sum_{i=0}^{L-1}\max\{1,k+1-i,k+2-L+i\}.
\]
For \(L\ge2k+1\), the positive extras are disjoint and \(B_k(L)=L+k(k+1)\).

For \(k=4\), the values at \(L=5,6,7,8\) are \(21,24,26,28\). The five rows of \(G^4\) have weights \(5,4,3,4,5\); all their nonzero coefficients stay nonzero for \(p>4\). This proves the exact 21.

## Cube: the missing two terms

For \(k=3\), \(B_3(5)=16\), \(B_3(6)=18\), and \(B_3(L)=L+12\) for \(L\ge7\). Only \(L=4\) needs a refinement. If \(n_3-n_0>3\), both extreme rows have at least 5 terms and the two inner rows have at least 3 each, already giving 16. Otherwise translate to \(n_i=i\). All four levels tie at each place. Their \(C_i\) valuations are therefore \(a+3-i\) at \(-1\) and \(b+i\) at \(1\), with \(a,b\ge0\). If \(a>0\) or \(b>0\), the extreme weights sum to at least 9 and one inner row has at least 4 terms while the other has at least 3. If \(a=b=0\), each inner row has exact multiplicities \(2,1\) in some order. A three-term row vanishing at both \(1\) and \(-1\) must have all exponents of the same parity: otherwise one parity class is a singleton, but the sum in each class separately vanishes. With all exponents of the same parity the two multiplicities are equal, by reflection. Hence each inner row needs 4 terms. The four rows of \(G^3\) each have 4, including modulo every \(p>3\).

## Where the collapse actually occurs

Newton polytopes add under multiplication, so the rectangular summand forces at least four vertices in any output polygon. In characteristic \(p>k\), the output \(G^p=1+X^p+Y^p-X^pY^p\) has exactly four terms and comes from \(H=G^{p-k}\). Each coordinate width of \(P\) is exactly \(k\) plus the corresponding width of \(H\), by extreme coefficient multiplication in a domain. The aperture claim follows.

The argument does not rely on testing finite boxes or on an assumption about the distribution of interior coefficients. It distinguishes a one-axis width bound (where ties are forced to see distinct exponents in the other axis) from a simultaneous excursion past both widths (where Frobenius becomes available).
