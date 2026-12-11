# The first wild action digit is a slanted norm, not a shorter invariant block

The [tame-marked cyclotomic evaluation](https://github.com/eliottcassidy2000/math/commit/70bb2a990ded8b34f5ec1d2b51c93b22a29e29de) sees its image fixed by the wild subgroup through depth pi^p. The next depth is not a numerical change in the Smith list: the image actually starts moving. Here is the full first-step module at depth **pi^(p+1)**.

Let p be odd, a>=2, O=Z_p[zeta_(p^a)], pi=zeta−1, and Q=O/(pi^(p+1)). Let U=1+p Z/p^a, h=|U|=p^(a−1), and H the tame subgroup of order d dividing p−1. View their action on the evaluation comparison as substitution on the polynomial variable **fixing the coefficient ring**, and the corresponding permutation of the evaluation slots. Put x=g−1 for the wild generator acting by the *inverse* of 1+p on the indices; then Q[U]=Q[x]/x^h. In tame character k, 0<=k<d, let m=(p−1)/d and t_j=k+dj, j=0,...,m−1.

**Exact formula.** For all j with t_j≠1 the wild orbit copy of the cokernel is

    Q[x]/(x^h, pi^(t_j) x^(h−1)).

If t_j=1, replace just that copy by

    Q[x]/(x^h, pi x^(h−1) − pi^p x^(h−2)).

Thus the first nonconstant wild term affects precisely the one linear-coordinate slot. For d=1 that slot lies in the trivial tame sector; otherwise it lies in character 1. Reducing by pi^p kills the slant and recovers the previous fixed-range formula.

## Trace the first derivative of the tame coordinate

Retain the integral tame eigen-coordinate W from the source note, so W(0)=0 as a polynomial in Y=X−1 and W'(0)≡1 mod pi. In a wild orbit represented by b prime to p, let w_b=W(zeta^b−1) (with W written in Y). Label its slots by exponent b(1+p)^r, 0<=r<h. Then modulo pi^(p+1),

    W(zeta^(b(1+p)^r)−1) = w_b + r b pi^p
                        = w_b (1+r pi^(p−1)).

Indeed the exponent is b+bpr modulo p²; a higher term changes the root by valuation at least p². The first change is r b (zeta^p−1), and zeta^p−1≡pi^p at this precision. W'(0) and w_b/pi reduce to 1 and b, respectively. Because Q has characteristic p and w_b has valuation one, this drift is visible only in the coefficient of W¹ in a polynomial in W. Higher powers contribute corrections divisible by pi^(p+1).

Choose one b from each tame coset of the nonzero residues mod p. In the character use the first m Newton columns W^k prod_(i<j)(W^d−w_(b_i)^d). Their evaluation at the chosen base slots, divided by pi^(t_j), is invertible triangular: different tame cosets give differences of w_b^d of valuation d, as in the tame comparison. Every later Newton column contains the m-factor product, so its constant evaluation vanishes in each group of base slots. Its possible coefficient on W¹ is divisible by pi^(dm)=pi^(p−1), which kills the drift too. Thus no later column contributes at this depth.

Write N=sum_(r<h)g^r=x^(h−1) and V=sum_(r<h)r g^r=−x^(h−2)−N in Q[U]. The inverse generator acts on tuple coordinates by r→r−1, so this ordering uses the actual regular representation. The constant parts of the low columns are pi^(t_j) times the invertible triangular matrix, times N. Conjugate the orbit coordinates by that matrix's inverse. In characters without a W¹ coefficient all relations are now diagonal fixed norms.

For d>1 and k=1, the W¹ column is the first one. Its wild drift vector is pi^(p−1) times its base evaluation vector multiplied by V. The coordinate change puts the single relation pi(N+pi^(p−1)V) in its own copy. Its unit multiple is the stated slanted norm. No later column in that character can have a visible W¹ coefficient because each extra factor contributes at least pi^d to that coefficient.

For d=1, the first two Newton columns are 1 and W−w_(b_0). The drift-vector decomposition after the same coordinate change is pi^p V e_1 + b_0 pi^p V e_0. There is already the independent relation N e_0. Replace the second basis vector by e_1+b_0 e_0; subtracting the resulting multiple of N e_0 gives the slanted relation in the second copy and changes no other relation. All subsequent W¹ coefficients are divisible by pi, so no additional drift appears.

## A directly detectable module difference

In the slanted copy, the image of x^(h−1) has Q-length two, not one. A scalar multiple of the slanted relation can be entirely in the highest power x^(h−1) only when its scalar is divisible by pi, since pi^p x^(h−2) would otherwise survive. Multiplying the relation by x contributes only pi^p x^(h−1), already a multiple of pi². Hence the intersection with the pure highest-power line is exactly pi² x^(h−1)Q. By contrast the fixed-norm relation pi x^(h−1) gives length one there. Both models impose the same total Smith-length cost; the wild action distinguishes them.

For example p=3,a=2,d=2 in the odd tame character leaves a single copy Q[x]/(x³,pi x²−pi³ x). The comparison is the fully split evaluation of one conductor, with a wild action kept on the **cokernel**; it is different from the [partial-splitting Smith formula](riemann_cyclotomic_partial_wild_fourier_seams_all_subfields_20261211.md), and neither one is an absolute shtuka construction.

Exact finite check: 4,080 shifted tame-coordinate evaluations agreed with the first-order drift formula in 39 cases with p=3,5,7,11, a=2,3,4 and every tame order d dividing p−1. These checks use the actual truncated coefficient ring F_p[pi]/pi^(p+1).
