# The first dyadic apex-square split has an exact chamber mass

Use the [sharp low-order square probe](https://github.com/eliottcassidy2000/math/blob/cb2dbfedfa4c241de4e771e20777820f28dc7416/research/gilbreath_dyadic_square_sign_probe_degree_20261214.md), the [dyadic edge classification](https://github.com/eliottcassidy2000/math/blob/b12e967c4288086f781aac0afda12b8e72cef6ae/research/weil_gilbreath_dyadic_square_exact_edge_classification_20261214.md), and the atlas distinction between [affine rank and pattern frequencies](https://github.com/eliottcassidy2000/abstract-structures/blob/4f18045a987e35a758d504e2a0694c1a36db321e/abstract-concepts/gilbreath-growing-affine-rank-and-fold-cube-divided-carry.md). Probability here means uniform weight on the finite cube of symbolic sign assignments. It is **not** the measure of chambers in positive Euclidean lifts or a prediction about prime gaps.

Remove the common power of two from the top increments. If the apex square splits at some dyadic modulus, let \(2^k\) be the first such modulus. There are exactly two residue classes at that first split, differing by \(2^{k-1}\). Their masses follow these rules:

* If \(k=3\), each mass is exactly \(1/2\).
* If \(k=4\), the two masses are \(1/2\) and \(1/2\), or \(1/2\pm 2^{-s-1}\) for an integer \(s\ge1\). In particular each class has mass at least \(1/4\), sharp.
* If \(k\ge5\), each mass is exactly \(1/2\), even though a general mod-\(2^k\) test can involve much higher order interactions.

**First two levels.** For \(k=3\) the normalized apex is even. Modulo 4 the apex is affine in the Boolean sign-flip variables, since each product with two flips has coefficient divisible by 4. The mod-4 half-bit is nonconstant by the valuation fork, so is balanced; squares are 0 and 4 modulo 8. For \(k=4\) the normalized apex is odd, and \((H^2-H(0)^2)/8\bmod2\) is a nonconstant quadratic Boolean form by the probe theorem. Let \(2s\) be the rank of its alternating polar form. If its restriction after removing the constant is nonzero on the radical, translation by that vector gives balance. Otherwise pass to the nondegenerate \(2s\)-dimensional quotient. Its signed sum has magnitude \(2^s\): square the sum, translate the second argument by the first, and orthogonality leaves only the zero translation. Lifting through the radical gives the asserted masses. The vector of increments \((1,1,0)\) has 48 sign assignments giving square 1 and 16 giving 9 modulo 16. The five consecutive primes \(41,43,47,53,59\) supply the normalized half-gaps \((1,2,3,3)\) and hence exactly these increments. This witnesses the sharp *symbolic distribution* even on residue input drawn from the real prime tape; it does not say primes realize the 64 symbolic sign choices.

**Higher first split.** Locking at precision \(2^{k-1}\) for \(k\ge5\) implies by the edge classification that the unique odd increment \(a\) sits at an extreme, with every other increment a multiple of \(2^{k-3}\). Let \(\alpha\in\{-1,1\}\) be the signed coefficient of \(a\) along its unique boundary path. Then
\[
 H=\alpha a+2^{k-3}B,\qquad
 H^2=a^2+2^{k-2}a\alpha B+2^{2k-6}B^2 .
\]
For \(k\ge6\) the last term vanishes mod \(2^k\). At \(k=5\) it depends only on \(B\bmod2\), which is independent of all signs. The function \(\alpha B\bmod4\) is affine in the sign-flip variables modulo 4, with even nonconstant coefficients, because multiplying any signed path product by the path sign \(\alpha\) gives another product of signs. The next square bit is therefore affine Boolean in these variables. It is nonconstant by the definition of the first split, so balanced. The one bit lost by keeping the lower precision is consequently never a rare branch at higher first splits.

This supplements the all-lift yes/no classification by exact weights of the first two outcomes. It neither averages the actual prime sign process nor bounds a wall height.
