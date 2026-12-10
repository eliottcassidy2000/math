# Full central displacement for every quaternion product with at least two factors

December 10, 2026. Extends the seminar's [two-factor nontriangular comparison](https://github.com/eliottcassidy2000/math/commit/663fa7fbc760cac3099a0c3b782f1e05d8eff60e) by a six-axis block that plugs into the same integral lattice for every odd number of factors.

Let \(G=Q_8^k\), \(k\ge2\), let \(z_i\) be the \(i\)-th center and \(\Phi=\langle z_i\rangle\). At sharp total rank
\[
 2^{2k}+2k-1+4k
\]
there is a first-dyadic essential augmentation with exact residual central profile
\[
 \operatorname{rank}_{\mathbf F_2}\!\left(\prod_{i\in I}z_i-1\right)=4|I|.
\]
In particular \(z_1\cdots z_k\) attains the absolute upper bound \(4k\) at this total rank. The order-eight exception remains: its sharp-rank displacement maximum is three.

## Rational cost

Every rational representation faithful on \(\Phi\) must have occurring central sign characters spanning its \(k\)-dimensional dual. Any nontrivial sign sector has dimension at least four: restrict to one \(Q_8\) factor on which its center acts by \(-1\), so the sector is a module over the rational quaternion division algebra over \(\mathbf Q_2\). The algebra is division since its norm, the sum of four squares, has no nonzero zero over \(\mathbf Q_2\): after normalizing some coordinate to be odd, the number of odd entries is one through four, and in each case their squares plus the even squares give a nonzero residue mod eight. Thus the rational cost is at least \(4k\); a direct sum of one Hurwitz detector per factor attains it. The elementary quotient costs at least \(2^{2k}+2k-1\) in the saturated \(\Phi\)-fixed sector. For any center element the difference lies rationally in the remaining sector, so the saturated lattice supporting its image has rank at most \(4k\) at sharp total rank.

## Composable coarse columns

Put \(r=2k\), and for each nonzero character \(\chi\in\mathbf F_2^r\) choose a binary column \(u_\chi\) of odd weight with \(\chi\cdot u_\chi=1\). The split rational character coordinates, with trivial coordinate vector \(a\), carry the lattice defined by
\[
 a\bmod2=\sum_\chi u_\chi x_\chi,\qquad \operatorname{aug}=\sum_i a_i .
\]
The lattice is stable and a character killing an overlap supplies a local augmentation-one frame. Its reduction has difference matrices \(\sum_\chi x_\chi u_\chi\chi^{\mathsf T}\), whose trace is the augmentation mod two. This also explains why the same local frames can be used independently of the choice of columns.

Partition the factor axes into disjoint blocks of two or three quaternion factors (every \(k\ge2\) is a sum of twos and threes). A character supported inside a block uses that block's chosen column, extended by zeros; a character meeting multiple blocks can use any unit column inside its support. Such extra columns are not needed in the lifts. The four-axis block is precisely the above linked two-factor certificate.

Here is a six-axis certificate for three quaternion factors. In order \(\chi=1,\ldots,63\), the column masks are:
    1,26,50,37,52,11,55,8,8,25,50,41,1,52,62,49
    26,21,52,19,38,16,16,16,8,59,19,42,13,49,16,38
    42,22,26,32,11,47,2,32,8,25,35,50,37,21,47,22
    44,32,2,35,59,41,38,22,56,2,11,59,61,38,50

Pack a matrix column-first in six-bit words, with low bit row one. A character selection mask selects \(\chi\) by bit \(\chi-1\). The six masks (hexadecimal) are
    7857d6335, 7cc35898e, 7cfe7cb8d, 49e8d2c8, d03087a9d, 2cd861bcb.
In each successive \(2\times2\) diagonal block they give matrices with local column masks \((2,1)\) and \((1,3)\) respectively, zero off that block. To check: XOR \(u_\chi\ll(6j)\) for every selected character and every coordinate \(j\) where \(\chi_j=1\). These are the two traceless source matrices of the Hurwitz detector after its fixed pair is sent to the coarse discrepancy coordinates in reverse order, as in the four-axis calculation.

## Gluing and reading the profile

Use the full \(\bigoplus_i\mathcal H_i/2\mathcal H_i\) detector, with its two fixed colors per factor sent to the two discrepancy rows of that factor. The certificates lift both independent source colors of each factor; the source lifts have augmentation zero because the difference matrices are traceless. They are independent modulo the discrepancy space since a nonzero source combination has a nonzero difference in its own factor. Thus the map is an equivariant injection, and we adjoin the half-lifts of its graph.

The product of all centers negates all pure detector factors and sees every glued direction independently, forcing any global fixed residual frame to be represented in the unglued lattice. Its matching coarse/detector differences would have trace zero because each individual detector source list is traceless. This rules out augmentation one. For a partial product of centers, precisely the detector summands with that sign change contribute to the image, and no pure detector residue is absorbed by the graph. The central profile follows. This is a finite integral descent construction.
