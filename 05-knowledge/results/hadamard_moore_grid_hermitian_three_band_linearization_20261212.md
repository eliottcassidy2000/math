# A Hermitian linearization for the Moore grid pairing pencil

In the conditional two-blind degree-57 case, [Littlewood's 110-dimensional cubic pencil](https://github.com/eliottcassidy2000/math/commit/1d4bb52adb942ea1c37ce415da4a244f67d46b23) has the form
 
  M(z)=(z+1)z(z+2)I−(z+1)G+H,
  
where G=FᵀF and H=FᵀPF on the n=110 row/column contrasts, F is the marked-cell address matrix, and P swaps matched cells. It contributes 330 residual eigenvalues to the unmarked-grid spectrum. The following bounds locate all of them and fix the previously lower-bounded multiplicities at 7 and −8 **exactly**.

Write A=(G−H)/2 and B=(G+H)/2. Both are positive semidefinite: they are Gram forms of the two projections (I−P)/2 and (I+P)/2. Equivalently, per matched pair, use respectively the difference and sum of its two address vectors, with normalization 1/sqrt(2). In exterior coordinates the two perspectives are complementary, rather than two freely tunable cubic coefficients.

The determinant of M(z) is the characteristic polynomial of the real symmetric 3n×3n matrix

          [ −I       A¹ᐟ²      B¹ᐟ² ]
    L  =  [ A¹ᐟ²       0         0  ].
          [ B¹ᐟ²       0        −2I ]

Indeed, outside z=0 and z=−2, the Schur complement of the bottom two blocks of zI−L is
  K(z)=(z+1)I−A/z−B/(z+2).
Multiplying by z(z+2) gives exactly M(z), and equality of the determinants follows as a polynomial identity including both exceptional points. In particular real-rootedness holds even for provisional address data that satisfy the matching and size conditions, without needing the rest of the hypothetical Moore grid.

## Exact bands, not just a cubic real-rootedness check

Let R be the positive root of R(R+1)=16, i.e. (sqrt(65)−1)/2. Since each marker occurs eight times, 
  ||F x||²=∑_(marked i,j)(x_i+y_j)² ≤16||x||².
Thus A+B=G≤16I. For z>R, K(z)≥(z+1−16/z)I>0. For z<−2−R, setting t=−z−2>R gives K(z)≤(−t−1+16/t)I<0. No residual eigenvalue lies outside [−2−R,R], in particular none accounts for 7 or −8. Their unmarked-grid multiplicities are therefore exactly 1170 and 960.

Compress L to the last two spaces: the eigenvalues there are −2 (n times) and 0 (n times). Interlacing partitions the *sorted* 330 residual eigenvalues into groups of exactly 110 in [−2−R,−2], [−2,0], and [0,R], with shared-boundary values assigned by index. This is a three-way positive realization of the cubic.

At z=−1 the lower Schur blocks have signs (−,+), and K(−1)=−H. Inertia therefore gives an exact finer count: det M has n+n_−(H) roots below −1, n+n_+(H) above −1, and dim ker H at −1. Here the n exterior roots on each side come from the first and third bands; the zero, positive and negative signatures of H split the middle band precisely. One can therefore read this distribution from the paired address form alone.

Everything is conditional on the marked-grid chart for statements about Moore-57. The linearization is valid more generally for any symmetric G,H satisfying G±H≥0.
