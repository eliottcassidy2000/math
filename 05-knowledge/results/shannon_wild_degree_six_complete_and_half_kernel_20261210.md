# The first gapped middle cutoff: exact degree-six wild pairing spectrum

This continues [the complementary-support census through degree five](fermat_wild_cutoff_rank_fourier_dual_20261210.md). The only additional size at degree six is three. The result concerns marked pairings in the formal local-field model, not fields or an absolute shtuka.

## Maximal kernel rigidity at the half-degree

Let d≥3, q=p^(2d), and consider the normalized map L=X^(p^d)+aX^(p^(d−1))+bX over F_q. If its F_p-kernel has dimension d, then a=0 and b^(p^d+1)=1, and conversely. The same conclusion for d=3 supplies the first noninterval middle cutoff.

To prove it, b is nonzero: if b=0 the polynomial is a p^(d−1)-st power of a polynomial of degree p and has too few distinct roots. On a root, set x_k=x^(p^k). For k≥d,
    x_k=−a^(p^(k−d)) x_(k−1)−b^(p^(k−d)) x_(k−d).
Expand x_(2d) into x_0,...,x_(d−1) using steps that lower k by 1 or d and stop at the first k<d. The coefficient of x_1 has a unique path: d−1 unit steps to d+1, and then a d-step. A unit step cannot enter 1 from outside the terminal block because d≥3. The coefficient is a product of d−1 nonzero powers of a and one of b if a≠0. But x_(2d)−x_0 vanishes on p^d points, so its reduction of ordinary degree at most p^(d−1) must be the zero polynomial. This forces a=0. Then x_(2d)=b^(p^d+1)x_0. The converse follows from the multiplicative equation x^(p^d−1)=−b: the norm of −b to F_(p^d) is one if and only if it has exactly p^d−1 nonzero solutions. Thus with all coefficients free on {0,d−1,d}, there are exactly (q−1)(p^d+1) maps of nullity d. Maps with leading coefficient zero cannot reach that nullity.

## All supports in degree six

A cyclic shift of offsets preserves ranks by composing with a Frobenius power. Negating all offsets also preserves ranks, by taking the adjoint under the field-trace pairing; the coefficients are just conjugated. Three offsets in the six-cycle have precisely the three unordered cyclic-gap patterns (1,1,4), (1,2,3), (2,2,2), represented by {0,1,2}, {0,2,3}, {0,2,4}.

For the gapped support {0,2,3}, evaluations on any two independent F_p vectors have rank 2 over F_q. Otherwise, for their nonzero ratio t, proportionality of the evaluation rows forces t^(p²)=t and t^(p³)=t; their fixed fields meet in F_p. The same property holds for {0,1,2}. Thus for either family one prescribed kernel line leaves q² maps and one prescribed kernel plane leaves q maps. Excluding the zero map, let
    B = q³−1 − [6 choose 1]_p (q²−1) + p [6 choose 2]_p(q−1).
For {0,1,2}, every nonzero map has nullity at most two and B is the invertible count. For {0,2,3}, the maximal-kernel count above gives
    invertible = B − p³(q−1)(p³+1).
These formulas are subspace Möbius inversion, including the dimension-three contribution with coefficient −p³. For {0,2,4}, all maps are F_(p²)-linear and already fill the 3-by-3 endomorphism space by dimension; the count is |GL_3(F_(p²))|. All other cardinalities in degree six have at most two retained or two deleted offsets, so use the previous census. In particular, this settles every wild-depth cutoff through extension degree six.

For p=3 the three counts, in this order, are 218,024,352; 217,473,984; and 339,655,680. The gapped support really occurs: for poles (10,13), f=6, take D=13+10/27. The allowed offsets are {0,2,3}. The size-three interval and gapped counts differ by 550,368 despite identical line and plane moments.

## Direct finite-field certificate
Over F_2[t]/(t^6+t+1), enumerating all 64³ coefficient triples for each support gives the following (kernel size: count) rows:
- {0,1,2}: 1:86184, 2:134946, 4:41013, 64:1.
- {0,2,3}: 1:81648, 2:142884, 4:37044, 8:567, 64:1.
- {0,2,4}: 1:181440, 4:79380, 16:1323, 64:1.
