# Tame Markoff–Hurwitz singular fibers have two exact integral readouts

In the notation of [Abdón–Oliveira–Capaverde–Pérez–Privitelli](https://arxiv.org/html/2612.27711v1), work over an unramified p-adic integer ring O with odd residue characteristic p and residue cardinality q. Put F=a+Σ a_i x^(d_i)−b x^m, where all a_i,a are units, D has the pure exponent columns d_i, p∤det D, and the mixed coefficient b is integral. The pure exponents are positive along their triangular prefixes; the mixed vector is all ones for the paper's triangular family. The torus calculation also allows arbitrary positive m. This isolates a complementary case to [Kaczynski's wild unit lifts](https://github.com/eliottcassidy2000/math/blob/ea42f9a199ffae8cda0e0a9ba50e8fe57d4cc58a/research/markoff-hurwitz-star-equivalence-integral-lift-thickness.md), where the pure exponent matrix may become singular in the residue characteristic.

## A. Every singular torus zero is Morse

Over the residue field put w=D^{-1}m and c=b x^m. The log-gradient vanishes exactly when a_i x^(d_i)=c w_i for every i. The pure monomial values are units. Hence if b is not a unit or any w_i vanishes, there are no singular torus zeros. Substitution in F=0 gives c(1−Σw_i)=a, so Σw_i≠1 and c itself is forced. Conversely the unique marked tuple of monomial values specified by these equations detects all singular torus zeros: test its membership in the exponent image, then take the whole fiber.

On such a point the log-Hessian is
```
H = c D (diag(w) − w w^T) D^T,
det H = c^n(det D)^2 (Π w_i)(1−Σ w_i) ≠ 0.
```
The determinant follows by the rank-one formula. Since the gradient is zero and all coordinates are units, the ordinary Hessian is congruent to the log-Hessian by a diagonal unit scaling. Its quadratic discriminant class is that of (c/2)^n (Π w_i)(1−Σw_i), with no unnamed orientation factor.

## B. Separate the quadratic form from the critical value

In each singular residue ball, multivariate Hensel applied to the gradient gives a unique critical point x*. About x*, an integral change of coordinates, compatible modulo every p^k, gives F=η+Q(z), where η=F(x*) and Q is half the ordinary Hessian at x*. One can construct it directly: kill each homogeneous term of degree j≥3 by a change of degree j−1 using the inverse Hessian. Write the homogeneous term as a sum of variables times degree j−1 polynomials, so no division by j is needed. The changes converge, with inverses, on z∈pO^n. In particular for k≥2 the count in the marked residue ball is zero if η is not divisible by p², and otherwise is p^{fn} times the count of Q(u)=−η/p² modulo p^{k−2}, with q=p^f and modulus p^0 assigned one solution. Indeed z=p u and one last digit of u is free.

For the remaining quadratic count, every nonzero residue solution is smooth and contributes q^((k−1)(n−1)); the zero residue is available only for target divisible by p, and at k≥2 can lift only if the target is divisible by p², at which point it gives the same two-depth recursion. Over a finite residue field of odd characteristic, dimension and determinant square class classify nondegenerate quadratic forms; they remain enough to classify their integral forms here by lifting a residue isometry successively (the first variation A↦H A+A^T H surjects onto symmetric matrices since 2 is invertible).

## C. All affine boundary roots are smooth in the triangular family

At a first zero coordinate j, only the pure monomials with index <j remain, as does the unit constant; the mixed product vanishes. Log-derivatives in the preceding unit coordinates see the independent pure exponent prefix matrix and its vector of nonzero monomial values. This derivative vector cannot vanish; j=1 is not a root. Each boundary residue root thus has exactly q^((n−1)(k−1)) lifts modulo p^k, regardless of whether later zero coordinates gain positive valuation or vanish identically. This retains the prefix strata needed in [Euler's torus/affine comparison](https://github.com/eliottcassidy2000/math/blob/553ec735d872d8d06c7339087536220bd51d9f95/research/triangular-markoff-exact-local-torus-diagonalization.md).

## A long delay with a nondegenerate Hessian

At p=5 use
```
F_L=x²+2xy²+1−4xy+5^L,    F_∞=x²+2xy²+1−4xy.
```
The residue root (1,1) is singular for all L≥1 and its unique critical lift remains (1,1). Its quadratic form is u²+2v², anisotropic modulo 5, so the valuation of a nonzero value is twice min(v₅(u),v₅(v)). For odd L the marked fiber has the same 5^(2 floor(k/2)) solutions as F_∞ through k=L, then no solutions at k=L+1 or after. For even L it instead has a lift at all depths: after scaling, every nonzero residue value of the nonsplit binary norm occurs and has nonsingular lifts. Below is a direct integer replay confined to the marked residue ball; columns are increasing k starting at one.

| L | Counts |
|---|---|
| ∞ | 1, 25, 25, 625, 625, 15625, 15625 |
| 3 | 1, 25, 25, 0 |
| 4 | 1, 25, 25, 625, 3750, 18750, 93750 |
| 5 | 1, 25, 25, 625, 625, 0 |

To replay, start with the pair (1,1) at modulus 5. At each step add independently i·5^k and j·5^k to the preceding coordinates, i,j=0,…,4, and keep exact zeros modulo 5^(k+1).

The arbitrary delay can therefore live entirely in the *critical value* even when the (tame) quadratic germ never changes. This is an integral counting theorem for the named triangular family, not an absolute shtuka construction.
