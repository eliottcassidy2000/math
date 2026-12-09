# From the radix-four sign bit to a forced lift on quartic knots

The wedge extractor works for the user's specified integer sign difference without assuming what it is. Here is a concrete arithmetic instance, combining the [prime-area sign](../rh_prime_area_mobius_quartic_20261208.md), [quartic-grid curvature argument](../rh_quartic_sampling_hinge_matrix_20261208.md), and the older [discrete missing-bit criterion](../prime_counting_missing_bit_20261209/README.md).

Let A(x)=sum_(p≤x)(x−p)log p, B(x)=A(2x)−4A(x). To make the sequence integer without needing an equality oracle for logarithms, replace log p by a rational certified lower approximant with error at most p^-2 (the elementary positive log expansion in the discrete criterion supplies these). Denote the resulting B by B_rat and put D(n)=floor B_rat(n). Then D(n)=B(n)+O(n) and step differences of D are O(n log n). Let M(n) be the first power of four strictly above 2^20 n^(3/2).

## Why a highest bit can force the sign without knowing an initial branch

General lemma: let M(n) be unbounded, nondecreasing powers of 4 with consecutive ratio either 1 or 4. Suppose |D(n+1)−D(n)|<M(n)/4 eventually. If the canonical residue always has zero high bit from some point on, eventually \(0\le D(n)<M(n)/2\) outright.

At fixed M the zero band is [jM,(j+1/2)M) for some integer j, and j cannot change under a step of size <M/4 while both bits are zero. At a switch to 4M, start from j=4q+r, 0≤r≤3. The small step can land only in the new q band if it lands in a zero band at all; r=3 cannot land in any zero band. This follows by placing the new value between (j−1/4)M and (j+3/4)M and comparing with intervals [(4q)M,(4q+2)M). At successive switches the branch index therefore follows floor(j/4). Nonnegative indices reach zero; negative indices reach −1, which cannot survive another switch. For the stated M(n), the modulus only jumps by one radix-four step eventually and the unconditional step bound is o(M(n)).

This concrete D has eventual zero high bit iff RH. The prior integrated formula under RH gives eventually 0.4 x^(3/2)<B(x)<2 x^(3/2): the prime-square constant is (2/3)(4−2sqrt(2)), and the zero-term absolute variation is at most (4+2sqrt(2))·0.0462. This justifies both the positive sign and the substantial headroom in the chosen modulus. Conversely zero bits force eventual D≥0 by the lemma. Interpolating between adjacent integers gives B(x)≥−O(x log x). The previous Mellin/Landau converse still applies with this buffer: normalize by x² and add C·log(x)/x, whose Mellin transform has no pole in Re(s)>1/2. It cannot cancel a nonreal zeta-zero pole there. This proves a precise version of the supplied criterion and does not prove the unknown bits are zero.

## A different sparse protocol: full residues plus a curved seam

At x_j=j^4 let h_j=x_(j+1)−x_j. With two actual starting values, the full residues of D(x_j) modulo M(x_j) determine the entire real-height sign test at the quartic knots. Predict the next value by continuing the preceding secant:
\[
 P_{j+1}=D(x_j)+\frac{h_j}{h_{j-1}}\big(D(x_j)-D(x_{j-1})\big).
\]
For large j the true next integer differs from this rational prediction by less than M(x_(j+1))/2. Indeed the total interval length on the two sides is g≤20j³ and each secant length is ≤10j³. The total variation of the derivative of B comes only from the two hinge lanes, with weight 2 at half-primes and −4 at primes. Using the [Montgomery–Vaughan short-interval bound](https://doi.org/10.1112/S0025579300004708), the prime log mass on either interval of length g or 2g is at most four times its length for sufficiently large j (the log of the prime is at most twice the log of the interval length). So variation is ≤32g and the secant prediction error for B is ≤6400j^6. The O(j^4) rational-rounding errors are lower order. The certified predictor therefore selects the unique congruent integer nearest to it.

For large j the two timed wedge reads in README give this **full residue**. With the two anchors, the sparse observer determines the real sign of D at every quartic knot. Under RH those signs are positive eventually; in the other direction the inherited quartic hinge interpolation with an O(x^(3/2)) buffer and the Mellin argument gives RH. This is an exact alternate sparse protocol using two wedge reports and two anchors, not a claim that isolated highest bits on the sparse quartic grid alone prevent aliasing. At ordinary consecutive integers one can use the simpler highest-bit lemma above.
