# Fermat hypotenuses, Bott ranks, and the local–global break in Pollock's problem

This combines the [Berggren–Petersen chambers](petersen_berggren_89_chambers_20261208/README.md), [Moore–Frobenius trace](1105_3315_moore_carmichael_gaussian_frobenius_20261208.md), [Zsigmondy clocks](zsigmondy_clock_geometry_natural_numbers_20261209.md), and [routed decimal certificates](decimal_clock_proof_portfolio_20261209.md). The [exact replay](../../04-computation/fermat_bott_simplex_pollock_replay_20261209.js) checks the Fermat certificate, the dimension break, and a bounded search for the five-tetrahedron route.

## 1. Fermat primality is exactly uniqueness of the Berggren address

Let \(F_n=2^{2^n}+1\), with \(n\ge1\). Every prime \(p\mid F_n\) has \(\operatorname{ord}_p(2)=2^{n+1}\), hence \(p\equiv1\bmod4\). For an odd integer \(H>1\) supported on primes \(1\bmod4\), the number of primitive positive Pythagorean triples with hypotenuse \(H\), legs considered unordered, is \(2^{\omega(H)-1}\). In Gaussian factorization, for each rational split prime all its powers must be on one side or its conjugate, or else both Euclidean parameters have a common rational prime divisor. All such choices are primitive; global conjugation identifies the two orientations of each pair. Odd norm ensures opposite parameter parity. Equivalently this counts nodes of the Berggren tree with that hypotenuse, not multiples or cyclic rotations.

No \(F_n\) for \(n\ge1\) is a proper perfect power. If an odd exponent \(k>1\) divided the power exponent, \(F_n=y^k\) would give a nontrivial odd factor \(1+y+\cdots+y^{k-1}\) of \(F_n-1\). An even exponent would make \(F_n\) a square, which it is not: it is one above the square \((2^{2^{n-1}})^2\). Thus \(F_n\) is prime if and only if the standard Berggren node at its hypotenuse is unique.

For the sixth **candidate** \(F_5\), the Gaussian identity is
\[
65536+i=(25-4i)(2556+409i).
\]
Reflect just the first factor to obtain \(62264+20449i\). The two distinct coprime, opposite-parity parameter pairs give the primitive triples
\[
(4294967295,\ 131072,\ 4294967297),\quad
(3458644095,\ 2546473072,\ 4294967297).
\]
The two viewpoints are enough to disprove primality without factoring the second Gaussian norm. To recover the certificate as an ordinary factorization, take gcd of the common hypotenuse with each of the cross sum and difference \(65536\cdot20449\pm62264\). These recover \(641\) and \(6700417\), respectively. This agrees with [Euler's result](https://arxiv.org/abs/math/0501118). It is not a proof that no later-index Fermat prime exists.

**Bott connection, precisely.** The real Clifford period adds eight anticommuting generators when the module dimension is multiplied by 16. Equivalently the [Hurwitz–Radon formula in Adams's vector-field theorem](https://www.jstor.org/stable/1970213) is \(\rho(2^{4a+b}u)=8a+2^b\) for odd \(u\), \(0\le b<4\), with \(\rho-1\) independent fields on the corresponding sphere. At \(F_n-1\), \(n\ge2\), \(a=2^{n-2}\), \(b=0\), so
\[
\rho(F_n-1)-1=2^{n+1}=\operatorname{ord}_p(2)\quad(p\mid F_n).
\]
This is an exact comparison of two ranks after aligning their inputs, not a topological restriction on factors. Both Gaussian orientations live at the same Bott rank. The discriminating information is the sign of one split factor, which the stable rank does not see. For \(n\ge2\) one additionally has \(p\equiv1\bmod2^{n+2}\): \(p\equiv1\bmod8\) and \(2\) is then a quadratic residue, so the order divides \((p-1)/2\).

## 2. Where three and five actually meet

A planar regular \(\{p,q\}\) tiling satisfies \(1/p+1/q=1/2\): the three possibilities are \((3,6),(4,4),(6,3)\). Strict inequality gives the five spherical possibilities \((3,3),(3,4),(4,3),(3,5),(5,3)\). The common object is the triangle link with angles \(\pi/2,\pi/p,\pi/q\); the curvature changes when its angle excess changes sign. This is separate from the three Berggren inverse chambers, which encode reduction of a rational slope, not three regular plane tessellations. In four dimensions there are six convex regular polytopes (5-, 8-, 16-, 24-, 120-, and 600-cell); in higher dimensions only the simplex, cube, and cross-polytope persist.

A separate graph-theoretic \(3,5,15\) follows from the diameter-two Moore identity \(A^2+A=(d-1)I+J\). Off the constant line the roots are \((-1\pm t)/2\) with \(t=\sqrt{4d-3}\). If \(t\) is irrational the multiplicities coincide, and trace forces \(d=2\), the 5-cycle. Otherwise \(t(m_+-m_-)=d(d-2)\). Multiplying by 16 and using \(4d=t^2+3\) gives \(t\mid(t^2+3)(t^2-5)\), hence \(t\mid15\). Excluding diameter-one \(d=1\), \(t=3,5,15\) give \(d=3,7,57\), respectively. These are necessary degrees; the last existence case is not settled by the identity. See [Hoffman and Singleton](https://www.mathpuzzle.com/MAA/29-HoffmanSingleton/Venn%20Diagrams/ibmrd0405H.pdf).

At \(d=3\) there is also a literal incidence version: the ten midpoint labels are the edges of \(K_5\), and a Petersen edge is two disjoint \(K_5\) edges. Choose the omitted vertex in five ways, then one of the three perfect matchings on the remaining \(K_4\). This is **15 = 5 × 3**. Embed the labels as the centered edge midpoints of a regular 4-simplex: with normalization they are the vectors proportional to \(e_i+e_j-(2/5)\mathbf 1\) in \(\mathbf 1^\perp\). Dot products are \(-2/3\) for disjoint pairs and \(1/6\) for intersecting pairs. This makes the jump from a 2D pentagon to the Petersen configuration precise while distinguishing graph degree three from its four-dimensional midpoint geometry. The \(K_4\) matching triple is also different from an orientation of the six edges of a four-vertex tournament.

## 3. Pollock's two-summand local theorem

**Every residue class modulo every positive integer is a sum of two tetrahedral numbers.** Two is sharp as a uniform local bound: one misses residues modulo 5. The same statements hold for the ordinary octahedral numbers \((2x^3+x)/3\).

For a tetrahedron use \(f(x)=(x^3-x)/6\), positive for \(x\ge2\); use the octahedral polynomial for the second case. At an odd prime \(p\ge5\), both polynomials reduce, after scaling, to \(x^3-\beta x\) with \(\beta\ne0\). The ordered collisions with distinct inputs lie on \(x^2+xy+y^2=\beta\), a nonsingular conic with at most \(p+1\) points. This elementary count follows by projecting from any rational point on the conic (or is vacuous if there is none): each direction gives at most one other point and a tangent direction consumes one of the directions. Cauchy–Schwarz therefore gives image size at least \(p^2/(2p+1)> (p-1)/2\), so the image plus itself is the whole field, by intersecting the image with its translate of the reflected image. Moreover each image value has a noncritical preimage. If \(t\) is a critical preimage, the other root is \(-2t\), with derivative \(3\beta\ne0\) in the unscaled polynomial. This supplies a unit derivative for Hensel lifting either chosen summand.

For tetrahedra at 2, \(f(2z)=(4z^3-z)/3\) is a bijection modulo every power of 2. At 3, \(f(3z)=(9z^3-z)/2\) is a bijection modulo all powers of 3. Each is linear mod the indicated prime with unit derivative. For octahedra at 2 use the original polynomial, and at 3 use \(f_O(3z)=18z^3+z\). CRT then joins the input congruence classes even with the denominators: a modulus factor \(p^a\) for the value is ensured by fixing inputs mod \(p^{a+v_p(6)}\). Representatives can be taken arbitrarily large and positive. Neither theorem asserts that two positive numbers sum to the specific integer, only that all congruence tests pass.

## 4. Higher simplex numbers: a uniform local construction and an exact counterexample

Use \(S_d(n)=\binom{n+d-1}{d}\), \(n\ge0\), counting nonnegative integer coordinates in a simplex of edge parameter \(n-1\) for \(n\ge1\). Its first difference is \(S_{d-1}(n+1)\) with the forward-difference convention, whereas the cube count \(n^d\) is a Cartesian product. A different natural lattice family on the cross-polytope is \(\#\{x\in\mathbb Z^d:\|x\|_1\le r\}=\sum_j2^j\binom dj\binom rj\), by choosing which coordinates are nonzero, their signs, and their positive composition. This is the **centered** cross-polytope convention, not Pollock's ordinary octahedral stacking formula. Already in dimension four there is no unique “polyhedral-number” extension without specifying the lattice and boundary convention.

**For every \(d\ge2\), \(2d-1\) simplex summands cover every congruence class.** Put \(P_d(x)=\binom{x}{d}\). For \(p>d\) the image has size at least \(\lceil p/d\rceil\) by the degree bound on fibers. With \(p=dq+r\), \(q\ge1,\ 1\le r\le d-1\), Cauchy–Davenport applied to \(2d-2\) copies gives \(1+(2d-2)q\ge p\) (or reaches \(p\) earlier). Reserve the last variable at the simple root \(x=0\). Its unit derivative lifts any such sum modulo all \(p^a\).

For \(p\le d\), let \(\ell=\lfloor\log_p d\rfloor\), \(j=p^\ell-1\). The formula for the derivative at a root gives
\[
P'_d(j)=\frac{(-1)^{d-1-j}}{d\binom{d-1}{j}},\qquad
d\binom{d-1}{j}=p^\ell\binom{d}{p^\ell}.
\]
The latter binomial coefficient is a unit by Lucas, since it reads the leading base-\(p\) digit of \(d\). On \(x=j+p^{\ell+1}z\), factor off \(x-j\) in \(P_d\); each remaining factor is its value at \(j\) times \(1+p^{\ell+1}z/(j-i)\), congruent to 1 mod \(p\) since \(0<|j-i|\le d-1\). Therefore \(p^{-1}P_d(j+p^{\ell+1}z)\) is a polynomial over \(\mathbb Z_p\) congruent to a nonzero multiple of \(z\), with unit derivative, and exhausts \(\mathbb Z_p\). Use at most \(p-1\) copies of \(P_d(d)=1\) to pick the residue and one adjustable variable for the multiple of \(p\); pad with zeros. Combine via CRT, fixing an extra \(v_p(d!)\) digits of precision in each input to clear the denominator.

**The global \(2d-1\) prediction fails at the first new dimension.** In dimension four, values below 64 are \(0,1,5,15,35\). To obtain 64 one can use zero or one copy of 35. Without 35 the sum needs four ones (by reduction mod 5) and at least four other terms. With 35 the residual 29 still needs four ones and at least three other terms. The minimum is therefore eight, attained by \(15+15+15+15+1+1+1+1\). The replay shows 64 is the first seven-term exception. This is why a purely congruential generalization of the 3-to-5 polygonal-to-tetrahedral count cannot prove even the next proposed universal bound. For the broad integer-valued polynomial framework, see [Mit'kin](https://www.mathnet.ru/php/archive.phtml?jrnid=im&option_lang=eng&paperid=1562&wshow=paper); the concrete local construction here specializes to simplex polynomials.

## 5. Testing the positive five-term route rather than just its shadows

Brady's [odd-cubic theorem](https://arxiv.org/html/1509.04316v2#S1) already applies to \((x^3-x)/6\), giving seven positive tetrahedra for all sufficiently large integers with an effective constant; it also gives the explicit octahedral threshold \(e^{10^7}\) for seven. [Basak, Dong, Saettone and Zaharescu](https://arxiv.org/abs/2608.08019) prove the icosahedral and dodecahedral assertions. The five-tetrahedral theorem is a different question.

For cubic \(f=(x^3-x)/6\), Brady's centered-pair maneuver has a five-term version with two rather than three pairs:
\[
N=f(u)+2f(m)+2f(rm)+m(h^2+rk^2), \qquad
|h|<m,\quad |k|<rm.
\]
Every witness is a sum of five nonnegative tetrahedral numbers; \(u\ge1,m\ge1,r\ge1\). The formula asks first for one correct residue \(f(u)\bmod m\) and then for a **bounded binary norm**. For \(r=1\), if the quotient is between 0 and \((m-1)^2\), the bound on each coordinate is automatic, and the Gaussian prime valuations give an exact test. For \(m\) supported on 2 and 3, the first step can always be met by the two local permutations, joined via CRT; this does not by itself ensure that \(u\) is short enough or the quotient has the desired factorization. More generally the positive list of allowable \(u\)'s can be grouped by residue, and different \(r\)'s are queried only when the first form fails.

An exact finite test through \(10^6\) made the selector concrete. With only \(r=1\), 1,239 targets are missed. Adding \(r=2\) leaves 181; adding \(r=3\) leaves 86, all \(\le 77,677\); adding \(r=4,\dots,10\) leaves 30, all \(\le27,253\). Unrestricted tetrahedral DP through the same bound checks that **all** targets take at most five, 241 require five, and the last observed four-term exception there is 343,867. These are finite results; in particular the last missed target of a restricted selector is not a global threshold. A sufficient target for the next proof is a uniform positive bounded-norm selector across the scales \(m\asymp N^{1/3}\), not any further fixed-modulus coverage. The Gaussian orientation that distinguishes the two Fermat triples is exactly the kind of information the binary norm test must still keep.
