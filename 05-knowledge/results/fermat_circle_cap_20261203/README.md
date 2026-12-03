# Fermat circles: an exact geometric test and a sharp excluded cap

Write F_n=2^(2^n)+1 and M=2^(2^(n−1)) for n≥1. The five known primes are F_0,...,F_4. The first unresolved number remains F_33 in the checked public record. This note does not prove that there are only five.

## An exact primitive-triangle target

F_n is composite if and only if x²+y²=F_n admits a second primitive positive solution up to order, besides (M,1). Equivalently, it is the hypotenuse of at least two distinct primitive integer right triangles. In fact, the count, up to interchanging the legs, is 2^(ω(F_n)−1).

Each prime divisor p of F_n divides M²+1, so p≡1 mod 4. In the Gaussian integers, a primitive point of norm F_n assigns the full power above each rational prime to one of the two conjugate primes, independently. Units and simultaneous conjugation give the stated count. Also F_n is not a proper prime power: if p^k−1 is a power of two, any odd prime divisor ℓ of k would give an odd geometric-series divisor >1. Thus k is a power of 2, and k≥2 would make F_n a square, impossible between M² and (M+1)². The two-squares characterization of primitive Pythagorean triples sends (x,y) to (|x²−y²|,2xy,F_n).

## Sharp cap, uniformly over every n≥5

For any second positive point, put x=max(x,y) by ordering the coordinates, and let u=M−x. Then y²=2uM+1−u², and u≥1, since x=M forces y=1. A finite modular certificate rules out every u in [1,3271] simultaneously for all n≥5. It is sharp:
62264²+20449²=2^32+1 and 65536−62264=3272.

The script computes the orbit of M_5=65536 under squaring modulo each of 26 auxiliary primes. Every orbit is periodic from the start and its period divides 840. Therefore t=n−5 mod 840 exhausts every exponent. For every u in [1,3271] and every phase t, an auxiliary prime gives a quadratic nonresidue for 2uM+1−u². At u=3272 the phase set surviving these tests is precisely {0,420}. The certificate is valid even for nonprimitive circle points. The auxiliary primes detect nonexistence of a point in this region; they are not being used as divisors of F_n.

The result extends qualitatively: every fixed cap u≤U is eventually free of nontrivial points, for any fixed U. Indeed u=1 would give y²=2M, not a square for n≥2. For each fixed u>1, write M=t^4 for n≥3. The affine equation y²=2ut⁴+1−u² has square-free quartic right side and genus one, so Siegel gives only finitely many integral points. Take the union over the finitely many offsets. This is an exclusion, not a source of second points.

## Why finite recipes stall

The identity F_n=2+∏_{j<n}F_j makes the F_n pairwise coprime. A fixed finite prime bank certifies compositeness at only finitely many indices, regardless of how its divisibility tests are scheduled. Moreover, if n≥2 and p|F_n is prime, ord_p(2)=2^(n+1), hence p≡1 mod 2^(n+1). Then 2 is a square modulo p by the supplementary law (p≡1 mod 8), giving p≡1 mod 2^(n+2).

There is a separate obstruction to any fixed-depth, bounded-digit two-square recipe. Fix k≥1, n≥k, put X=2^(2^(n−k)), D=2^(k−1). Now F_n=X^(2D)+1. Suppose a point is given by (A(X),B(X)), where A,B are integer polynomials of degrees at most D and coefficient magnitudes at most H; their coefficients may vary with n. If X>2(D+1)H²+1, then A²+B²−Xvar^(2D)−1, as a polynomial in the formal variable Xvar, has all coefficients of absolute value less than X. If it vanishes at X it is identically zero: divide away the smallest power with nonzero coefficient and reduce modulo X. But over Q(i), Xvar^D±i are irreducible conjugates, by the degree of a primitive 4D-th root of unity over Q(i). The polynomial identity forces A+iB to be a unit times one of these factors (its degree is D). Since its leading coefficient is in Z[i] and has norm one, the resulting point is just (M,1) up to symmetry. Thus any successful second-point construction of this type needs unbounded digits, of size at least sqrt((X−1)/(2(D+1))).

## Controls and sources

The audit exhausts the circles for 1≤n≤5, checks Pépin for 1≤n≤12, and obtains actual second points for n=5,6,7,8 by flipping one Gaussian factor recovered with Cornacchia from a known factor and the root M of −1.

- [Fermat Search](https://www.fermatsearch.org/)
- [Cowie's factor and compositeness tables](https://64ordle.au/fermat/small/)
- [Mlucas Fermat testing notes](https://github.com/primesearch/Mlucas/blob/main/docs/Fermat-testing.md)
- [Siegel's integral-point theorem, as discussed by Bennett, Győry, and Pintér](https://annals.math.princeton.edu/wp-content/uploads/annals-v177-n1-p04-p.pdf)
- [Gauss–Wantzel theorem](https://www.math.stonybrook.edu/~aknapp/download/b2-alg-inside.pdf). A sixth Fermat prime would double the current catalogue of odd constructible side counts, from 32 to at least 64, counting 1 formally and counting the known primes' products. Equivalently, there are exactly 31 actual odd regular constructible polygon sizes if and only if there are exactly five Fermat primes.

The missing step is a uniform source of second points (or a nonconstructive reason they exist) for every remaining index. The methods here exclude several simple recipes but leave the conjecture open.
