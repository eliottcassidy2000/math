# The all-prime tridiagonal frontier law for single affine edits

The [sharp seven-symbol result](https://github.com/eliottcassidy2000/math/commit/7a7e494d1a3f95cb16821a08b2594e5abfb9783f) has an exact version for odd primes of any size in the subclass where every defective slice is obtained by editing **one value** of an affine permutation. This is not the unrestricted optimization for primes above seven.

Write p=2m+1. Fold the nonzero increments into sign pairs, ordered 1,...,m. Suppose the slice agrees with g(x)=a x+b, a nonzero, except that g(e) is incremented by nonzero h. For any input increment i, precisely two transitions have changed: those starting at e and e−i. They have folded output increments ai−h and ai+h instead of ai; delete a term if it is zero. Thus the unnormalized matrix has row

    (p−2) unit(ai) + unit(ai−h) + unit(ai+h),

with sign-folding on the unit index. Changing h only conjugates the basic symmetric matrix by the permutation of increments given by multiplication by h. In units of h the matrix is, up to one extra row permutation from a, the tridiagonal path

    H = (p−2) I + adjacency(1--2--...--m) + E_(m,m).

At m=1 this is the one-by-one entry p−1. The loop at m is the fold of m+1 back onto m. The missing edge at 1 is the killed zero increment.

The vector with coordinates sin(iπ/p), 1≤i≤m, is positive and satisfies the interior eigenvalue equation. Its boundary values satisfy v_0=0 and v_(m+1)=v_m. Therefore

    ρ(H) = ||H||₂ = p−2+2 cos(π/p).

For the norm equality, H is real symmetric nonnegative; the positive eigenvector identifies its Perron root, whose magnitude dominates every other eigenvalue. Permuting rows or columns preserves the singular norm. Every single affine edit therefore has exactly this largest singular value, regardless of the algebraic slope, though its Perron root need not attain it. Equality in the Perron bound for an individual slice requires that the row permutation preserve the strictly increasing positive singular vector (unique by irreducibility of H, with m=1 trivial). This forces its multiplier on folded sign pairs to be the identity, i.e. a=±1.

Now allow arbitrary permutive companion slices. Their folded matrices are doubly stochastic after dividing by p, so their Euclidean norm is at most p before normalization. If all t≥1 defective slices are of single affine edit type, the norm of the aggregate is at most

    pM − t(2−2 cos(π/p)).

Equality in the overall maximum is attained by one affine edit with slope ±1 and all remaining folded matrices pI, the latter obtained by the 2p dihedral permutations of the cyclic addresses. It follows that at every radius R within this subclass the exact normalized maximum is

    1 − (2−2 cos(π/p))/p^R.

For p≥5 the distinguished changed address and the affine base are unique (two distinct affine functions can agree at most once; two proposed bases would agree on at least p−2 addresses). Thus there are exactly 2p²(p−1) labeled optimal *edited* slices in the subclass: two slopes, p offsets, p edited addresses, p−1 nonzero edits. With M=p^(R−1) one can choose the sole edited slice in M ways. Moreover equality requires pI companions: for a doubly stochastic folded matrix to preserve the Euclidean norm of the strictly ordered distinguished positive vector, equality in Jensen forces each output row to use just one input coordinate. The resulting coordinate permutation must then fix that vector to attain the Perron equality for the aggregate. There are exactly 2p permutations of the alphabet preserving distance 1, by the automorphism group of the p-cycle. Therefore the number of maximizing labeled gates in the subclass is

    2 p²(p−1) M (2p)^(M−1),    p≥5.

At p=7 this specializes to 588 M·14^(M−1), the entire known equality family. At p=11 the construction already gives a candidate with deficit (2−2 cos(π/11))/11^R. Proving optimality beyond the affine-edit subclass requires controlling the new kinds of defective slices, not refining the path calculation.
