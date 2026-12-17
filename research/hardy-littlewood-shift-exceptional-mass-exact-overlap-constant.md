# Exact mass of exceptional shifts for two marked prime patterns

The [parallel-twin exceptional-mass bound](https://github.com/eliottcassidy2000/abstract-structures/blob/02bc2e91719d200084990d25665486b4d15821f8/concepts/guarded-computation/parallel-twin-shift-sharp-exceptional-mass.md) showed the correct order δ log² log(1/δ). Here the leading coefficient is exact, and the exponent is the maximum size of an overlap of the two marked patterns.

Let A,B be fixed finite nonempty admissible sets of integer offsets. Put K=|A|+|B|, let D=A−B, and set m=max_(d∈D)|A∩(B+d)|. For any prime p define
    L_p = max_(r mod p) (1−|A∪(B+r) mod p|/p)/(1−1/p)^K ,
where the cardinality counts the union of residue sets. Write S(h) for the K-offset singular series of A∪(B+h); set S(h)=0 on the finitely many exact overlaps h∈D to keep the same dimension. For any integer X and 1<=N<=X, write δ=N/X. Uniformly as δ->0,
    max_(E ⊂ {1,...,X}, |E|=N) sum_(h∈E) S(h)
      ~ N C_(A,B) [log log(1/δ)]^m ,
    C_(A,B) = exp(m γ) product_p [ L_p (1−1/p)^m ].
Here γ is Euler's constant. The product converges absolutely after the indicated normalization, and is positive. Indeed both patterns are admissible; at any prime choose r aligning one missing residue of B with one missing residue of A, so L_p>0. For p sufficiently large, each pattern is internally distinct mod p and the distinct integer differences d∈D give distinct residues mod p. The largest overlap then has size m, making L_p(1−1/p)^m=1+O_(A,B)(p^(−2)).

For two identical patterns C_(A,A)=S(A) exp(|A| γ), because r=0 maximizes alignment at every prime. For twins this is **2 C_2 exp(2 γ)**. For twin-versus-single patterns it is **2 C_2 exp(γ)**, with power one instead of two. The overlap count here is a property of the marked offsets, not a generic bound on a four-prime count.

## Upper bound with unit tail cost

Choose r=log(1/δ)·log log(1/δ) and y=10 r for small δ (enlarge the fixed 10 harmlessly for the fixed patterns). The local factors through y are bounded pointwise by the maximizing product. By [Mertens' product theorem](https://arxiv.org/abs/1809.04888),
    product_(p<=y) L_p ~ C_(A,B) (log y)^m
                        ~ C_(A,B) [log log(1/δ)]^m.
Beyond y remove the generic factors (1−K/p)/(1−1/p)^K, whose product is 1+O_(A,B)(1/y). Denote the remaining nonnegative residual product by T(h), putting it zero on exact overlaps. For p>y it differs from one only when p divides one of the nonzero integers h−d, and then the excess is at most m/(p−K). For the r-th moment use Hölder over the fixed number |D| of translates. Each one becomes
    (1/X) sum_(h<=X, h−d!=0)
       product_(p>y dividing |h−d|) (1+m/(p−K))^(|D|r)  = O_(A,B)(1).
Indeed its nonnegative squarefree divisor expansion has local coefficients O_(A,B)(r/p), and the count of nonzero multiples of q among |h−d| is at most 2(X+|d|)/q. The Euler product costs exp(O_(A,B)(r/y)), bounded uniformly. Consequently (1/X)sum T(h)^r=O_(A,B)(1). Hölder on E now gives
    (1/N)sum_(h∈E) T(h) <= [O_(A,B)(1)/δ]^(1/r) = 1+o(1).
The moment order going to infinity faster than log(1/δ) is what preserves the leading constant.

## Lower bound at every sparse density, not just primorial densities

Take y_0=c log(1/δ) for a sufficiently small fixed c. Chebyshev's prime bound gives P=product_(p<=y_0)p <= X/[2(N+|D|)] for all sufficiently small δ. For each p<=y_0 choose an independently maximizing residue. By CRT there is one progression mod P on which all these factors attain L_p. It supplies at least N non-overlap shifts in [1,X]. On that progression, the factors beyond y_0 are bounded below by the generic product 1−O_(A,B)(1/y_0); they cannot appreciably undo the small-prime maximum. Since log y_0~log log(1/δ), the truncated product gives the required lower bound.

This puts an exact model price on dropping a sparse exceptional set in the [parallel-quadruple reduction](https://github.com/eliottcassidy2000/math/blob/18b975f1572787ac7538ddfabfc41dc9b765d951/research/hardy-littlewood-triangle-deficit-from-almost-all-parallel-quadruples.md). It is a theorem about the singular-series weights. The real tuple count has only the available upper-sieve comparison, not this sharp constant or a matching lower bound. Cancellation on the retained actual primes remains open.
