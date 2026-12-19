# The cubic projective clock has an identifiable exceptional coset

**PROVED**, conditional only on the existing hypotheses when interpreted as a tribonacci clock. The projective line statement is unconditional for every prime p≡1 mod 3. This sharpens the [cubic-coset second-moment law](euler-chan-pak-tribonacci-projective-cubic-cosets.md), not the Chan–Pak conjecture or the frequency of maximal-period primes.

On the points of PG(2,p) represented by nonzero x in F_(p³) up to F_p scalars, label cosets by
```
χ(x) = Norm(x)^((p−1)/3) ∈ μ_3.
```
This is a projective label since multiplying x by a scalar multiplies its norm by a cube. For the line Tr(x)=0, the counts in labels 1,ζ,ζ² satisfy
```
n_1≡0 (mod 3),       n_ζ≡n_(ζ²)≡1 (mod 3).
```
For the general line Tr(a x)=0 the label of the distinguished count is χ(a)^(-1).

Let 4p=A²+27B² with A≡1 (mod 3) and B>0, the classical prime Eisenstein representation (e.g. [the Jacobi-sum normalization](https://aimspress.com/aimspress-data/math/2024/10/PDF/math-09-10-1292.pdf#page=14)). The numbers of zero phases over the full state period in the three cosets, each projective point read three times, are exactly
```
p+1+A,       p+1−(A+9B)/2,       p+1−(A−9B)/2.
```
The first is the distinguished coset just labelled, and the last two are unordered. In particular the three zero-phase counts are always distinct. The distinction is stronger than the square-root bound: the exceptional count is the only one divisible by nine. No claim is made about which of the other two counts has the larger value for a named choice of ζ.

## From projective Frobenius to exact counts

Frobenius x↦x^p preserves both the trace-zero line and each norm-cubic coset. Its orbits there have size 1 or 3. A projectively fixed x satisfies x^p=λx with λ³=1. For each λ the eigenspace is one-dimensional over F_p: any two nonzero solutions have scalar ratio, and existence follows from the image of x↦x^(p−1) being the norm-one subgroup. The λ=1 line is scalar and has nonzero trace. Each remaining eigenline has trace zero and Norm(x)=x³, so its coset label is x^(p−1)=λ. This gives the exact congruences. Scaling the line by a gives the general label.

Write S=p+1. The previously proved projective difference-set identity is Σ_(i<j)(n_i−n_j)²=2p, with Σn_i=S. Set A=3n_1−S and |n_ζ−n_(ζ²)|=3B in the trace-zero normalization. Substitution gives A²+27B²=4p and A≡1 mod 3. If any two counts were equal, the difference identity would make p a square. Thus B>0 and all the counts are distinct. Eisenstein uniqueness now gives the stated exact values. At p=7 the projective counts are 3 and the pair {1,4}; at p=13 they are 3 and {4,7}. These incidence examples do not assume that either prime has the tribonacci maximal-period property.

## A separate label for the singular point

After scaling the first trace read to Tr(x), let the second read be Tr(βx) for β outside F_p. Their unique common projective point is represented by x=β^p−β^(p²): both traces vanish by cyclic cancellation, and the difference is nonzero. Its norm is the product of the three cyclic conjugate differences. The cubic character of that norm is exactly the singular point's coset label in this normalization. Thus the distinguished *count* coset and the singular *point* coset have separate explicit descriptions; the latter need not be determined by the three counts alone. This is a finite projective incidence statement, with no lift to a higher digit inferred.
