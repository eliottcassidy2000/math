# The cubic projective clock has an identifiable exceptional coset

**PROVED**, unconditionally for projective incidence; the interpretation for the particular tribonacci recurrence is corrected below. The projective line statement is unconditional for every prime p≡1 mod 3. This sharpens the [cubic-coset second-moment law](euler-chan-pak-tribonacci-projective-cubic-cosets.md), not the Chan–Pak conjecture or the frequency of maximal-period primes.

On the points of PG(2,p) represented by nonzero x in F_(p³) up to F_p scalars, label cosets by
```
χ(x) = Norm(x)^((p−1)/3) ∈ μ_3.
```
This is a projective label since multiplying x by a scalar multiplies its norm by a cube. For the line Tr(x)=0, the counts in labels 1,ζ,ζ² satisfy
```
n_1≡0 (mod 3),       n_ζ≡n_(ζ²)≡1 (mod 3).
```
For the general line Tr(a x)=0 the label of the distinguished count is χ(a)^(-1).

Let 4p=A²+27B² with A≡1 (mod 3) and B>0, the classical prime Eisenstein representation (e.g. [the Jacobi-sum normalization](https://aimspress.com/aimspress-data/math/2024/10/PDF/math-09-10-1292.pdf#page=14)). The following are the three **tripled projective counts** (equivalently the phase counts for a hypothetical norm-one generator):
```
p+1+A,       p+1−(A+9B)/2,       p+1−(A−9B)/2.
```
The first is the distinguished coset just labelled, and the last two are unordered. In particular the three zero-phase counts are always distinct. The distinction is stronger than the square-root bound: the exceptional projective count is the only one divisible by three. No claim is made about which of the other two counts has the larger value for a named choice of ζ.

## From projective Frobenius to exact counts

Frobenius x↦x^p preserves both the trace-zero line and each norm-cubic coset. Its orbits there have size 1 or 3. A projectively fixed x satisfies x^p=λx with λ³=1. For each λ the eigenspace is one-dimensional over F_p: any two nonzero solutions have scalar ratio, and existence follows from the image of x↦x^(p−1) being the norm-one subgroup. The λ=1 line is scalar and has nonzero trace. Each remaining eigenline has trace zero and Norm(x)=x³, so its coset label is x^(p−1)=λ. This gives the exact congruences. Scaling the line by a gives the general label.

Write S=p+1. The previously proved projective difference-set identity is Σ_(i<j)(n_i−n_j)²=2p, with Σn_i=S. Set A=3n_1−S and |n_ζ−n_(ζ²)|=3B in the trace-zero normalization. Substitution gives A²+27B²=4p and A≡1 mod 3. If any two counts were equal, the difference identity would make p a square. Thus B>0 and all the counts are distinct. Eisenstein uniqueness now gives the stated exact values. At p=7 the projective counts are 3 and the pair {1,4}; at p=13 they are 3 and {4,7}. These incidence examples do not assume that either prime has the tribonacci maximal-period property.

## A separate label for the singular point

After scaling the first trace read to Tr(x), let the second read be Tr(βx) for β outside F_p. Their unique common projective point is represented by x=β^p−β^(p²): both traces vanish by cyclic cancellation, and the difference is nonzero. Its norm is the product of the three cyclic conjugate differences. The cubic character of that norm is exactly the singular point's coset label in this normalization. Thus the distinguished *count* coset and the singular *point* coset have separate explicit descriptions; the latter need not be determined by the three counts alone. This is a finite projective incidence statement, with no lift to a higher digit inferred.

## Condition on the second read's coset: exact pencil inventory

Write G=F_(p³)^×/F_p^× additively only at the level of its three labels; D is the trace-zero line. Every projective line is a unique translate gD. Fix D as the first read. For a second, distinct line of label j, count intersections in point-coset i, with i,j in Z/3. The exact number of choices is
```
M_(i,j) = n_i (n_(i−j) − [j=0]).
```
Indeed, through a fixed point x of D of label i the translates are g=x/y with y∈D, and g has label j exactly when y has label i−j. Exclude y=x (the original line) when j=0. Each different line meets D in just one point, so summing over x introduces no multiplicity. The column totals are (p²+p+1)/3−[j=0], and the row totals are p n_i, as independent checks. This conditions the earlier 3,0,0 joint-zero law on the actual class of the additional read rather than just on linear independence.

The same argument counts all higher pencils. Prescribe an ordered list of other, mutually distinct lines with r_j of label j. The number whose common point on D has label i is
```
n_i ∏_(j=0)^2 (n_(i−j)−[j=0])_(r_j),
```
where (z)_r=z(z−1)…(z−r+1), with value 1 when r=0. For a clock traversing each projective point of a coset once, such a pencil gives exactly one common zero phase in that coset and none in the other two. This is an inventory of possible read sets, not a claim that a prescribed collection of clock seeds realizes every pencil.

For p=7, label the nontrivial cosets so (n_0,n_1,n_2)=(3,4,1). If the two lines have the same label their intersections split (6,12,0); the smallest coset cannot carry the singular point. A second line of label 1 gives (3,12,4) instead. The exclusion is geometric, not a higher-adic lifting phenomenon.

## Correction for the actual tribonacci period

The [norm-one cube identity](https://github.com/eliottcassidy2000/math/blob/62a8ca0ac3df9e8982195b01f43ac339101e46ba/research/chan-pak-tribonacci-cubic-norm-one-factor-three.md) shows that the old hypothetical full period p²+p+1 is impossible for this particular cubic when p≡1 mod 3 is irreducible. The root has order dividing (p²+p+1)/3, which is coprime to p−1. At maximal **short** order, the state therefore visits every projective point of its coset once, not three times. The actual zero-phase counts in that case are the displayed tripled counts divided by 3, and the unique distinguished coset's actual count is divisible by 3, not necessarily by 9. The pencil and projective incidence proofs are unchanged.
