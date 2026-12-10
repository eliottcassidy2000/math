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


## All internal half-degree marks

The maximal-nullity argument works for every support {0,s,d} in degree 2d. Trace adjoint followed by a shift by d exchanges s and d−s. If s≠d/2, take s>d/2, and write a_step=d−s. The unique path from 2d to j=d−2a_step>0 consists of two a_step moves followed by a d move. Indeed j+a_step<d, so only the d move can be last, and the total distance only allows one d move. Its coefficient forces the middle coefficient to vanish. Thus every off-center mark has exactly (q−1)(p^d+1) maps of nullity d. Only the centered mark can behave differently: when d is even and s=d/2, every 2-plane over F_(p^{d/2}) gives its unique monic subspace polynomial in this support, by Moore interpolation. Its maximal-nullity count is (q−1)[4 choose 2]_(p^{d/2}).

## Degree seven is completely determined, with a characteristic-two exception

For a three-offset support modulo 7, one can shift offsets and choose a generator σ of the Galois group. The arithmetic progression class has 21 triples (seven centers and three unoriented nonzero steps, with a unique center). The orbit of {0,1,3} has 14: x↦2x+1 cycles its three entries, and an affine involution stabilizing it would fix a center and exchange the other two, making it an arithmetic progression. These two classes exhaust all 35 triples. Changing the generator is used only to write the calculation in σ, not assumed as a rank equivalence at fixed σ. The Moore kernel bound for powers 1,σ,...,σ^d applies because the fixed field is F_p: any nonzero σ-polynomial of degree d has F_p-kernel dimension ≤d. An elementary proof eliminates a root u by substituting x=uy and factoring on the right by σ−1, using that the resulting coefficient sum vanishes; induction reduces the upper bound by one, with kernel of σ−1 of dimension one.

The progression has no nonzero nullity-three maps. In the other class write a monic map as σ³(x)+a σ(x)+b x. On a root put x_i=σ^i(x) and write a_i=σ^i(a), b_i=σ^i(b), subscripts mod 7. Reduction using steps 2 and 3 gives
    x_7=−a_4 a_2 b x_0 + (−a_4 a_2 a + b_4 b_1)x_1 + (a_4 b_2 + b_4 a_1)x_2.
If nullity is three, then x_7−x_0 must have zero coefficients by the Moore bound. The first coefficient gives b=−1/(a_4 a_2). The residual x_2 coefficient becomes −2/a_6. The x_1 coefficient vanishes precisely if the field norm of a is 1 (on substituting b). In odd characteristic this is impossible because the x_2 coefficient is nonzero. In characteristic two every a≠0 has norm 1. Conversely, when the three coefficients vanish, use skew-polynomial factorization. Over F_(p^7), the kernel dimension of σ^7−1 is seven. The computed reduction means σ^7−1=G L in the skew polynomial ring with σ a formal generator; deg(G)=4. The Moore bound gives dim ker(G)≤4, so the seven-dimensional identity G L=0 forces rank(L)≤4 and nullity(L)≥3. Thus the converse also holds for every generator.

Consequently for q=p^7, the three-offset full-rank count is
    B_7=q³−1−[7 choose 1]_p(q²−1)+p[7 choose 2]_p(q−1)
except for nonprogressions in characteristic two, where it is B_7−p³(q−1)². Here line and plane moments follow as before since each nonidentity power of σ generates the cyclic group of prime order. Together with the complement formula, this determines every support through degree seven; the full histogram follows from the same moments and the maximal-nullity count. In the original wild model p is odd, so the characteristic-two distinction belongs to the finite pairing code, not an extra claimed ramification case.
