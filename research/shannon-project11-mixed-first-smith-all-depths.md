# Two transverse cuts give the first Smith layer for every mixture

**Exact; ordinary depth-one polynomial lattice only.** This joins [Hadamard's single derivative](https://github.com/eliottcassidy2000/math/blob/6b7be76f16122fe1698665c99adc55cf13a782bd/research/hadamard-project11-mixed-depth-first-smith-layer.md) and [Riemann's full derivative block](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ded37854130b56aa34eecba023d4e9b18e43f9d5/research/riemann-translation-smith-complete-derivative-first-layer.md), and fills in every intermediate count.

Let P contain polynomials of degree < N over Z_p. Compose a differences with p-adic unit steps and b differences with nonzero p-divisible steps. Let S be the sum of the step valuations. All Smith valuations are at least S and their multiplicity at S is zero if a or b is at least p. Otherwise, write N = Q p² + R, 0 ≤ R < p². The multiplicity is

    Q (p−a)(p−b) + f(R).

Here is an O(p) cutoff formula. Set T=R−1−a. For 0≤d≤2p−2 set

    m_d = max(0, min(d,p−a−1) − max(0,d−b+1) + 1),
    k_d = max(0,d−p+1),
    c_d = ceil((p d − T)/(p−1)).

Then

    f(R) = Σ_{j=0}^{p−1} max(0,min(p−a,T−pj+1))
           − Σ_{d=0}^{2p−2} max(0,m_d−max(0,c_d−k_d)).

For p=5, a=b=2, the full block has rank 9 and the first entry in the partial block is at R=5:

    R=0..25: 0,0,0,0,0,1,1,1,1,1,2,2,2,2,3,4,4,4,4,5,6,6,6,7,8,9

## Why the two cuts compose

Dividing each p-divisible step h by its p-power gives a unit times D=d/dx after reduction: on x^n the normalized terms of order at least two contain an extra h by the monomial binomial formula. A unit difference modulo p is Δ=shift-by-one minus identity times an invertible polynomial in Δ; Δ^p=D^p=0. Thus the desired multiplicity is rank(D^b Δ^a). Put Y=x^p−x, W=Y^p. Both operators preserve each W^q block with basis x^i Y^j, 0≤i,j<p, degrees q p²+i+pj. For Δ use the falling factorial x basis, which is unit triangular at fixed j. Its image in a block of size R consists of x^iY^j with i<p−a and i+pj≤R−1−a. In particular, after a truncation the image has two cuts, one on x-degree and one on the physical degree.

To compute the kernel intersection, use the virtual block algebra F_p[X,Y]/(X^p,Y^p) on its given vector-space basis. This is not a claim that the source polynomial algebra is truncated or that Y^p=0 there. On this block the source derivative acts as ∂_X−∂_Y, while the x-degree cut is the kernel of ∂_X^(p−a), with Y held fixed. In s=X+Y, t=Y these become independent partial derivatives. Their joint kernel therefore has basis s^i t^j with i<p−a, j<b, giving dimension (p−a)b before the weighted cutoff. This subtracts from p(p−a) in a full block.

In total homogeneous degree d of the virtual algebra the joint kernel basis is s^i t^(d−i), where max(0,d−b+1)≤i≤min(d,p−a−1), giving m_d columns. Coefficients in row X^kY^(d−k) are binom(i,k), with available rows k≥k_d. The weighted-degree cut excludes precisely rows k<c_d. The first m_d available rows have nonzero determinant: factor binom(i,k_d) out of column i, leaving evaluations at the distinct i of polynomials of degrees 0 through m_d−1 with nonzero leading coefficients. All relevant factorials are below p, and i≥k_d because b<p. Consequently any initial segment of those rows has independent constraints, and reading additional rows cannot increase the rank past m_d. This proves the displayed subtraction without a modular rank oracle. Elimination on the original monomial matrices gave agreement on 4,250 trials (p=2,3,5,7; 1≤N≤34; 0≤a,b≤p).

The two cuts are simultaneous in the same marked chart. The cutoff evaluation uses the order of physical degrees, so merely counting two separate marginals would miss the partial block. This computes neither higher Smith valuations nor higher Witt carries.
