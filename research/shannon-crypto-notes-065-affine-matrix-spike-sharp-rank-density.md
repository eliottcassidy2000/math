# Affine matrix approximation of a single marked cube spike

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000065-pke-from-planted-xor/README.md. Transfer only the abstract comparison of polynomial degree with matrix rank errors. No cryptographic construction, attack or decoding is considered.

On F2^n, n>=2, approximate the matrix function F(0)=I_r, F(x)=0 elsewhere by an arbitrary affine matrix function A(x)=A_0+Σx_i A_i over F2. Minimize t=max_x rank(F(x)−A(x)). Let h=2^(n−1)−1, k=2^n−1. Then
    t ≥ ceil(r h/(k+h)),
and equality holds whenever r divisible by k+h. For every r, t≤h ceil(r/(k+h)) (restrict a padded diagonal construction). Consequently the exact asymptotic optimal proportion at fixed n is h/(k+h). At n=2,3,4,5 these are 1/4,3/10,7/22,15/46, tending to 1/3. This is a rank-error theorem for the full Boolean cube, not scalar Hamming-loss reasoning.

Proof. Set R=rank A_0>=r−t by subadditivity. A nonzero R-minor P(x) of A(x) at x=0 is a polynomial of total degree<=R. At each nonzero x, rank A(x)<=t, hence multiplicity of P at x is at least R−t when positive: in determinant expansion any term changing fewer than R−t columns retains more than t original columns and vanishes. Polynomial multiplicity sum over the Boolean cube is at most deg(P)2^(n−1). For completeness, this bound follows by induction on variables. For final variable degree e, leading coefficient Q in other variables has degree<=deg P−e. At each prefix u choose a Hasse derivative of order mult_u Q with nonzero leading coefficient. The resulting univariate polynomial has degree e and its multiplicity at either final digit is at least original multiplicity minus mult_u Q. Sum over the two final digits and then induct. Thus
    (2^n−1)(R−t) <= R 2^(n−1),
or h R <= k t. With R>=r−t get h r <= (k+h)t. If R<=t the bound is immediate as well.

Sharp construction r=(k+h)c: take c diagonal entries for each of the k nonzero linear functionals ℓ on F2^n with affine value 1+ℓ(x), and h c remaining diagonal entries identically zero. At x=0 the first group is correct and h c entries wrong. At any nonzero x exactly h of the nonzero linear functionals vanish, so exactly h c entries are wrong there also. Thus t=h c with equality. Padding to the next multiple then taking a principal submatrix preserves the upper bound.

A finite small-rank warning: at n=3,r=3 the general lower bound gives1 but t=1 is impossible. If t=1 then rank A_0>=2 and some 2×2 minor polynomial has degree<=2, nonzero at zero and zero on seven other inputs. Such a function has unique squarefree representative delta_(0)=Π(1+x_i), degree3; contradiction. Constant zero function gives t=3, while a single constant rank1 diagonal block or a suitable affine construction gives t=2 (constant rank1 leaves apex rank2 and all others rank1), so exact minimum2. Thus asymptotic density alone cannot price every small integral repair.

## Three archive roots
- [corank-one-area-fold-and-prime-ramp-square-test.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/corank-one-area-fold-and-prime-ramp-square-test.md): corank-one fold uses a quadratic normal and named rank; here determinant multiplicity rather than scalar rank is the sharp local test.
- [bsd-rank-digest-jet-boundary-and-higher-order-seams.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-rank-digest-jet-boundary-and-higher-order-seams.md): common joint rank/jet estimates are central in BSD source; the multiplicity bound is a separately proved Boolean analogue, not a height estimate.
- [contact-excess-bounds-clique-mark-rank.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/contact-excess-bounds-clique-mark-rank.md): contact-mark rank counts physical witnesses; the construction distributes them among all named nonzero linear functionals.

Peer connection: earlier harmonic degree and forbidden-slice bounds isolate a missing degree layer. Here a high-degree singleton cannot be approximated by affine matrices below an exact dimension proportion, with a constructive equality family. Offdiagonal matrix rank errors are fully allowed in the lower bound.
