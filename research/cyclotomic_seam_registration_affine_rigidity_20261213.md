# Integral cyclotomic contraction detects affine registration

**Status: PROVED.** Let V=F_p^r and q=p^r, with p prime and r≥1. Work in O=Z_p[ζ_p], with uniformizer π=ζ_p−1 and v(p)=p−1. For any permutation σ of the *named* middle addresses define
```
C_σ(F,G)=q^(-1) Σ_(x∈V) F(ζ_p^x) G(ζ_p^σ(x)),
```
where both marked coefficient packets are in O[V*], the O-span of all characters χ_a(x)=ζ_p^(a·x). Then:

1. C_σ is integral for **all** integral coefficient packets exactly when σ is affine over F_p. It already suffices to test G equal to the r coordinate characters and F any single input character.
2. For an arbitrary registration, every such contraction has valuation at least min(0,2−r(p−1)). This bound is sharp across all permutations and packets. When r(p−1)>2, a single transposition attains it with two reciprocal linear characters. Thus arbitrary independent re-registration can introduce a denominator even if the *full exact* character coefficients are available.

This is different from the [precision lost while recovering coefficients from rounded evaluations](https://github.com/eliottcassidy2000/math/blob/d557d3f05381a79f1062164272cf0c5bad6af0b5/research/fermat_cyclotomic_seam_digit_loss_20261213.md); the new loss is in the contraction itself. Ordinary unnormalized matrix multiplication still has no division loss.

## Exact affine rigidity

For any pair a,b let n_j count points x with a·x+b·σ(x)=j. The numerator of C_σ(χ_a,χ_b) is Σ n_j ζ_p^j. In the integral basis 1,ζ_p,…,ζ_p^(p−2) it has coefficients n_j−n_(p−1). This basis follows from the monic cyclotomic polynomial (and the equivalent π-power basis via integral triangular binomial conversion). Thus the quotient by q belongs to O exactly when all counts are mutually congruent modulo q. Because counts are nonnegative and sum to q, they are then either equal, or one is q and the rest are zero. Respectively the average is zero, or a root of unity.

Now fix b a coordinate character and vary a. The complex Fourier transform of x↦ζ_p^(b·σ(x)) therefore has every normalized coefficient either zero or of absolute value one. Parseval says their squared absolute values sum to one. Hence just one character occurs, with coefficient a root of unity. Reading exponents shows that b·σ(x) is an affine function of x. Repeating this for all coordinate b makes σ affine; as a permutation its linear part is invertible. Conversely, an affine σ takes every character to a phase times a character, so the usual orthogonality formula is integral. The same argument works for testing any basis of output characters.

Thus the number of integral registrations is q·|GL_r(F_p)|, among q! permutations. At q=8 with p=2 this is 1,344 of 40,320; at q=5 with p=5 it is 20 of 120.

## Universal two-digit cancellation and its sharp failure

Write F_x=F(ζ_p^x) and G_x=G(ζ_p^x). All evaluations of F agree modulo π and likewise for G, because all character values are 1 modulo π. Subtract the integral identity-frame contraction. By permuting the sums of G, the change is
```
q^(-1) Σ_x (F_x−F_0)(G_σ(x)−G_x).
```
Its numerator is in π²O. This proves the lower valuation bound, including constant packets of valuation zero.

For sharpness choose u≠v and a with a·(u−v)≠0. Let σ transpose u and v, fixing everything else; take F=χ_a, G=χ_−a. The original contraction is 1 and its numerator change is (F_u−F_v)(G_v−G_u), of valuation exactly two. If r(p−1)>2 the change has strictly negative valuation and cannot cancel against 1. Examples: for p=2,r=3 the contraction is 1−4/8=1/2; for p=5 and r=1 swapping 0 and 1 gives 1+(ζ_p+ζ_p^(−1)−2)/5, of valuation −2. When r(p−1)≤2 the lower bound zero is attained by constants.

## Verification and dictionary

Exact exhaustive checks on all registrations of (p,r)=(2,2),(2,3),(3,1),(5,1) give respectively 24/24, 1344/40320, 6/6 and 20/120 integral registrations. Reproduce by permuting the p^r address vectors; for each input character and output coordinate, form the p-bin histogram and test that each bin count is congruent to the last modulo p^r. No floating point or p-adic approximation is used in these checks.

The underlying operator is the permutation of evaluation addresses conjugated by the character table, with an optional sign change for the dual character label. Retaining affine coordinates and the common middle frame makes its coefficient matrix a monomial matrix with unit entries; forgetting the frame can turn it into a matrix with poles. This establishes a necessary and sufficient condition for **all** packets, not for any particular restricted low-degree family, and imposes no analytic spectral or shtuka assertion.
