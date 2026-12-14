# An elliptic trace counts all three Hall cubic splitting types

In the [equal-shape ternary Hall family](https://github.com/eliottcassidy2000/math/blob/de758d1db6b7bb14bd9afe8964b457e3ddbe0c1a/research/ramanujan_hall_ternary_equal_shape_infinitely_many_cubic_fields_20261214.md) the optimal error is 2K+x where f_K(x)=x^3−x^2+3K²x−K²=0. Fix p>3 and vary K through nonzero residues. Let F(T)=27T⁴−9T²+1, Z be its number of roots, and A,B,C count separable factorization types (1,1,1), (1,2), (3). Put chi for the quadratic character extended by zero and a_p=p+1−#E(F_p) for E:y²=z³−27, using [the standard Frobenius trace convention](https://math.mit.edu/classes/18.786/2024/LectureNotes22.pdf). Then
```
A + B + C = p−1−Z,
A − B + C = −chi(−3)−chi(−1)−a_p,
3A + B   = p−3−chi(−3)−chi(−1)−2Z.
```
These determine all three counts from one elliptic trace and one quartic root count.

**Sign read.** Frobenius acts on a Vandermonde of the roots by its permutation sign, so the quadratic character of the discriminant gives that sign. Here the discriminant is −4K²F(K). Set G(U)=−27U²+9U−1. Counting preimages under K↦K² splits the sum of chi(G(K²)) into the sums of chi(G(U)) and chi(U G(U)). The first is −chi(−27)=−chi(−3) by the nondegenerate quadratic sum. In the second put x=−27U: 729 U G(U)=x³+9x²+27x, then z=x+3 gives z³−27. Since 729 is a nonzero square, the second sum is precisely −a_p. Exclude K=0, whose quartic-character contribution was chi(−1).

**Root read.** Count pairs (K,X) with nonzero K and f_K(X)=0. Outside X∈{0,1,1/3}, solve K²=X²(1−X)/(3X−1); there are 1+chi((1−X)(3X−1)) choices. The three excluded X contribute none. The quadratic sum over all X is −chi(−3), and the only nonzero character contribution at an excluded X is chi(−1) at zero. This gives total p−3−chi(−3)−chi(−1). Every singular nonzero K has a double and a simple rational root; a triple root would have to be 1/3 and would impose simultaneously K²=1/9 and K²=1/27. Subtract 2Z to obtain 3A+B.

**Inert-side counts.** At p=2 mod 3 cubing permutes the field and gives a_p=0. The character of −3 is −1 since t²+t+1 has no root, so G has no root and Z=0. Writing c=chi(−1) gives A=(p−2−3c)/6, B=(p−2+c)/2 and C=(p+1)/3. Even permutations tie odd ones at p=5 mod 12 and lead by two at p=11 mod 12.

**Replay.** Direct root counts verified 4,388 nonzero residues for all primes 5 through 211. At p=7, (A,B,C,Z,a_p)=(0,0,4,2,−4); at p=19 it is (0,12,4,2,8); at p=23 it is (4,10,8,0,0). Varying K in a finite field is not varying p for a fixed number field, and the trace identity does not establish GRH or the Erdős #600 gap.