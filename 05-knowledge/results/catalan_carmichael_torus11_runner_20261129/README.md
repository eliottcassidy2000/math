# Catalan's unit gap, an eleven-sheeted torus, and a lonely-runner substitution

**PROVED:** normal form and finite-torus kernel; ordinary leading-form
obstruction and a torus-preservation criterion for polynomial Keller maps;
unit-group comparisons. **FINITE-EXACT:** three lonely-runner margins and
witnesses. No new solution to the planar Jacobian, Carmichael totient, or
general lonely-runner problems.

Inheritance: [Carmichael twins and Catalan carries](../modular_789_bridge_20261116/README.md)
distinguish a scalar equality from a transported boundary. The earlier
[F1 shared-root surface](../session59_f1_geometry_and_information_20261025/toric-shared-roots/RESULT.md)
keeps Frobenius and stratum information rather than just point counts.
The [square-sum and Fano session](../square_sum_fano_moore_trades_20261129/README.md)
tests when local labels lose a real circuit, while the
[11-cyclotomic quintic](../quintic_tate_fermat_pollock_packets_20261129/README.md)
already records the arithmetic role of its degree-five part.
Here the extra datum is the **multiplicative placement** of the four
summands, not another equality of their cardinalities.

## 1. Keep the partition into 9 and 8, and a degree 11 appears

The two sums are $2+7=9=3^2$ and $3+5=8=2^3$; their unit gap is
the one in [Mihăilescu's theorem](https://cir.nii.ac.jp/crid/1360861291719640320).
Use the two summands as exponents of two different coordinates:
$$
F(x,y)=(x^2y^7,\ x^3y^5),\qquad
A=\begin{pmatrix}2&7\\3&5\end{pmatrix},\qquad \det A=-11.
$$
The sums give total degrees; the determinant is extra information.
Regrouping the *same four entries* into rows $(2,3),(5,7)$ gives
determinant $-1$ and a torus automorphism, but loses the Catalan
degree pair. The sums alone do not determine the determinant.

On the torus take $u=x/y^2$. Then
$F=(u^2y^{11},u^3y^{11})$. Divide the second output by the first
to recover $u$, and divide the first by $u^2$ to recover $y^{11}$.
Thus unimodular coordinate changes on the source and target
give the exact normal form $(u,y)\mapsto(u,y^{11})$.
The kernel is $(z^2,z)$ for $z^{11}=1$.

* Over any cyclic phase group of size $m$, every attained output
  has $\gcd(m,11)$ preimages. In particular the phase groups of
  sizes 8 and 9 both see a bijection, but size 11 detects the
  full kernel. Over the real phase torus the kernel points are
  $(2j/11,j/11)$.
* Over a finite field $\mathbb F_q$, use $m=q-1$ instead. The
  point map is bijective over $\mathbb F_8,\mathbb F_9$ and over
  every Fermat-prime field, which has $q-1$ dyadic. None of
  those tests detects generic degree 11. In characteristic 11
  it is bijective on the torus over *every* finite extension,
  even though the map is inseparable and the kernel group
  scheme is nonreduced.
* Over $\mathbb F_2$, the full kernel first splits over
  $\mathbb F_{2^{10}}$. The five **nontrivial inverse pairs**
  $\{z,z^{-1}\}$ are first individually defined over
  $\mathbb F_{2^5}$, since $2^5=-1\bmod11$ and no smaller
  power of 2 is $\pm1$. The coordinate $z+z^{-1}$ recovers the
  inverse pair in any field: its two possible lifts are roots
  of $X^2-(z+z^{-1})X+1$. Frobenius on the five pairs acts by
  the single cycle $[1],[2],[4],[3],[5]$, with brackets denoting
  exponents modulo sign. This is the finite-field version of
  the degree-five real cyclotomic quotient over $\mathbb Q$.
  The role of 32 here is **descent after forgetting orientation**,
  not the earlier enumeration of 32 orientation rules.

This is a model over $\mathbb F_1$ in the precise
[monoid-scheme sense](https://www.kurims.kyoto-u.ac.jp/EMIS/journals/BAG/vol.49/no.2/b49h2dei.pdf):
over the free abelian character lattice, the map is given by
the integer exponent matrix, and has cokernel of size 11.
The unextended monoid has no ordinary operation of adding elements
to express $9-8=1$; the row sums are the grading by $(1,1)$.
The cokernel or the whole functor of cyclic phases retains much more
than evaluation on the trivial unit group alone.

## 2. Planar Jacobian: a leading obstruction and a boundary test

Over characteristic zero, if the leading homogeneous terms of
$P,Q$ are exactly $x^2y^7,x^3y^5$, no lower terms can make a Keller
pair (a polynomial pair with nonzero constant ordinary Jacobian).
The degree-15 term of $J(P,Q)$ is $-11 x^4y^{11}$, and no
lower-degree edit can change it. This is the ordinary Jacobian;
the torus logarithmic determinant is the different invariant $-11$.

More generally, choose nonnegative exponent rows
$(a,9-a),(b,8-b)$. The logarithmic determinant is $8a-9b$.
It equals $\pm1$ only at $(a,b)=(1,1)$ and $(8,7)$, by reduction
modulo 9 and the stated ranges. These are genuine torus automorphisms,
yet neither supports an ordinary Keller lift with those top monomials:
their leading determinants are nonzero monomials of degree 15.
The determinant can vanish only at $(0,0),(9,8)$, i.e. both leading
monomials are powers of the **same** variable.
Without assuming monomial leading forms, a degree-(9,8) Keller pair
would have top forms proportional to powers of the same linear
form. Indeed their Jacobian vanishes, and Euler's identity makes
$\nabla H/H$ and $\nabla K/K$ proportional in ratio $9:8$ for
top forms $H,K$; hence $H^8/K^9$ is constant. Unique factorization
and coprimality of the degrees give the assertion. This is just the
leading-form necessity, not a claim that such a Keller pair exists.

**A test across all finite extensions does have some force.** Suppose
an integral polynomial Keller pair sends the finite torus into itself
over *every extension* of $\mathbb F_p$, for infinitely many primes
$p$. Then the only such maps are nonzero coordinate scalings and
their compositions with coordinate swap. For each such $p$,
a coordinate polynomial with this property has no zeros on the
algebraic-closure torus, so it is a Laurent-ring unit by the
Nullstellensatz. The units are scalar monomials. Since a finite
polynomial's nonzero integer coefficients survive at all but
finitely many primes, both original coordinates must be monomials.
Their ordinary constant determinant forces the sum of their two
exponent rows to be $(1,1)$, and nonzero determinant leaves precisely
the stated maps. This is a boundary-preserving subclass only.
A Keller map need not preserve the torus, and bijectivity on just
the prime-field torus is weaker than the hypothesis. The degree-11
example explains why both restrictions matter.

## 3. Carmichael: equal size, equal exponent, or equal whole group?

The [Carmichael totient conjecture](https://math.dartmouth.edu/~carlp/PDF/carmichaelconjecture.pdf)
asks whether a nonempty totient fiber can be a singleton. It
is not a conjecture about the Carmichael exponent $\lambda$.
This example has two different kinds of collision:

| Modulus | $\varphi$ | $\lambda$ | Unit group |
|---|---:|---:|---|
| 5 | 4 | 4 | $C_4$ |
| 8 | 4 | 2 | $C_2^2$ |
| 7 | 6 | 6 | $C_6$ |
| 9 | 6 | 6 | $C_6$ |
| 12 | 4 | 2 | $C_2^2$ |

Thus $5\to8$ preserves count but changes the group, seen by the
kernel of squaring (2 vs 4). The substitution $7\to9$ is invisible
even to the full abstract unit group: *all* multiplicative power
equations transfer under an isomorphism. Yet the rings are different,
and adding zero and nonunits supplies extra information. For example,
the ring of modulus 9 has a nonzero nilpotent (3), but the field of
order 7 has none. The 8-to-12 comparison similarly shows that group
data alone do not even recover the ring's characteristic.
For the two Catalan moduli, the totient fiber is concretely
non-singleton: $\varphi(5)=\varphi(8)=4$ and
$\varphi(7)=\varphi(9)=6$. No global assertion about the conjecture
follows.

## 4. Lonely runner: the two replacements are not neutral

For positive speeds $V$ with one stationary observer, use
$\kappa(V)=\max_t\min_{v\in V}\|vt\|_{\mathbb R/\mathbb Z}$.
This is the usual [lonely-runner convention](https://pagesperso.g-scop.grenoble-inp.fr/~seboa/sebo_files/papers/jctb98runner.pdf).
Keep 2 and 3 and replace the two primes by their equal-totient
partners 8 and 9. Then glue both sets of constraints:

| Speeds | Exact margin | Unique maximizing time in $[0,1/2]$ |
|---|---:|---:|
| $2,3,5,7$ | $1/4$ | $1/4$ |
| $2,3,8,9$ | $4/11$ | $2/11$ |
| $2,3,5,7,8,9$ | $2/11$ | $1/11$ |

The substitution raises the margin by $5/44$; keeping both
sets of constraints cuts the new margin in half. For the first row,
a putative margin above $1/4$ forces $t\in(1/8,1/4)$ from speeds
2 and 3, then $t\in(1/8,3/20)$ from speed 5, which speed 7 excludes.
For the second, a margin above $4/11$ forces
$t\in(2/11,7/33)$ from 2 and 3; speed 9 excludes that interval.
The stated times give the lower bounds. For the third row, work at the proposed margin $2/11$. Speeds 2, 3
and 5 restrict $t$ to $[1/11,9/55]\cup[13/55,3/11]$ in the half
circle. Speed 7 trims these to $[1/11,9/77]\cup[13/55,20/77]$.
Speed 8 removes the second interval and trims the first to
$[1/11,9/88]$. On this last interval speed 9 reaches the margin
only at $1/11$. The replay also checks uniqueness in the first two
rows.
Each distance is piecewise linear, with corners at $j/(2v)$;
intersections of slopes of two distance functions satisfy
$(v+w)t\in\mathbb Z$ or $(v-w)t\in\mathbb Z$.
An equal-slope coincidence creates no additional corner.
The replay checks precisely these events, along with the endpoints.

The two denominator-11 optima are balanced by the **same two
contacts**, speeds 2 and 9, with $2+9=11$; the times $2/11$ and
$1/11$ occur among the second-coordinate phases of the kernel
in section 1. This is an exact common clock in this example,
not a general transfer from torus degree to loneliness.
The lost information in the arithmetic substitution is the
joint ordering of arcs along the same circle time, not a local
totient or root-of-unity count. This is the same reason a good
marginal list of local times cannot replace the common-time check
in the prior runner method.

## Replay

Run python3 replay.py for the rational breakpoint maxima, unit
invariants, phase kernels and the Frobenius inverse-pair cycle.
