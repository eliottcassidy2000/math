# Exact apex-one contact deficit at every prefix width

Let I=[0,n−1] in Boolean-subset order and let a be a coefficient vector over any field, with a_empty=1. Write C for its support size and V for the support size of its subset-zeta transform on I. In the binary two-shore contact code the marked apex is omitted from each edge, giving deficit C+V−2. For every integer n≥1 set

    r = floor(log₂ n),     Q = 2^ceil(r/2).

Then the exact minimum of C+V is **Q + ceil(n/Q)**. In particular, the exact marked binary deficit is Q+ceil(n/Q)−2. This extends the [113–128 band](https://github.com/eliottcassidy2000/math/blob/342ac70c9d1f196c07e82f62cb2e89401729cda9/research/gilbreath-pascal-apex-product-equality-on-truncated-collars.md) and the [one-hole boundary](https://github.com/eliottcassidy2000/math/blob/29ec8c3b6d8b8cecf370715fd56ca0c38c987e61/research/gilbreath-pascal-apex-product-rigidity-and-one-hole.md) without classifying all optimizing vectors.

Fixing the lowest log₂ Q coordinates in the product of factors (1−x_i) gives C=Q, since Q≤n, and output support on the multiples of Q, hence V=ceil(n/Q). This is a construction on the truncated cube, not an assumption that either support of an arbitrary optimizer is a power of two.

## Lower bound

Use the [marked-apex product inequality and full-cube staircase](https://github.com/eliottcassidy2000/math/blob/1fbebd65e0f0ff03f0d3578fdd9b70bd07b9af64/research/littlewood-gilbreath-pascal-contact-apex-sparsity-uncertainty.md). The case n=1 is immediate. Write N=2^r and t=n−N, and split on the next highest bit so the lower slice has length N and the upper slice has length t. Write A,B for lower and upper coefficient weights; U,V₁ for lower and upper transformed weights. Thus C=A+B, V=U+V₁. The lower constant stays one.

Suppose contrary to the claimed lower bound that D=C+V < Q+ceil(n/Q). Since D is integral, n>Q(D−Q). Combining this with CV≥n gives

    (C−Q)(V−Q) > 0.

**Odd r.** Here N=Q²/2 and n<Q². The hypothesized D is strictly less than 2Q, so C,V<Q. But the lower full cube, with A≤C<Q, must have output U≥N/(Q/2)=Q by its sharp staircase. This contradicts V<Q.

**Even r.** Now N=Q² and n<2Q². By CV≥n≥Q² we have D≥2Q, so the strict product sign implies C,V>Q. Since D<3Q, both are less than 2Q. The full-cube staircase gives U≥Q from A≤C<2Q; it also gives A≥Q since otherwise U≥2Q>V. Put x=C−Q and y=V−Q, so 0<x,y<Q. If t=0 then n>Q(D−Q) is already impossible because D≥2Q. For t>0 consider the constant in the polynomial producing the upper output:

- If that constant is nonzero, the upper output has at most C contributing coefficients before transformation, so the upper product inequality gives t≤C V₁≤(Q+x)y≤Q(x+y).
- If that constant cancels, the upper input coefficient slice itself has nonzero constant. Its transform is the difference between the upper output and the restriction of the lower output. Its weight is at most V, so t≤B V≤x(Q+y)≤Q(x+y).

In both cases n=N+t≤Q²+Q(x+y)=Q(D−Q), a contradiction. This proves the formula for both parities.

## Consequences and check

Within each dyadic band the exact deficit is a staircase rising by one every Q sites. The normalized support sum (minimum C+V divided by 2√n) has liminf one, attained at even dyadic powers, and limsup 3/(2√2), attained at odd dyadic powers. Indeed ignore the ceiling at a vanishing relative cost; with x=n/N, the even-band ratio is (1+x)/(2√x), increasing from 1 to 3/(2√2), and the odd-band ratio is (2+x)/(2√(2x)), decreasing from 3/(2√2) to 1. Thus the continuous product relaxation loses up to about 6.07% asymptotically, and the loss is a dyadic phase effect.

An exhaustive binary check of 1,048,575 apex-one vectors over widths 1 through 20 agrees: for each width and each odd n-bit mask, XOR lower registers into their corresponding upper registers for each binary coordinate, and minimize the sum of the two popcounts. Width 42 has minimum deficit 12; width 81 has 17; width 96 has 18; widths 127 and 128 both have 22.

This is a sharp exclusion for the local Pascal model. Neither the parity transform nor an optimizing coefficient support supplies consecutive-prime heights or proves the unsigned Gilbreath wall.
