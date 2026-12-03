# Three roles of 23: rational cycle, Fibonacci phase, and the cost Euler factors

## Morton–Raianu: distinguish two cubics

In [Arithmetic properties of 3-cycles of quadratic maps over Q, v5](https://arxiv.org/html/2105.07435v5),
Sections 2–3 give the rational parameter and the minimality
of -29/16. Theorem 5 writes the three signed numerators as
norm forms from K=Q(gamma), gamma^3-gamma-1=0, discriminant
-23. The coordinate permutation on the marked three-cycle
is represented on the parameter s by -(s+1)/s. Section 4
uses absolute numerators in its graph: the graph discards
orientation and sign. Theorems 9 and 11 distinguish recovery
from three numerator marks from generic recovery with two.
Neither the graph nor an arbitrary labeling of a triangle by
A,B,C itself recovers its dynamics.

The other period-three cubic displayed in Section 2, in our
numerator coordinate t=4x, is instead

    C(t)=t^3+t^2-41t+23.

Its polynomial discriminant is 496^2, not -23. The two
fields also behave differently at 23:
- x^3-x-1=(x-3)(x-10)^2 mod 23. The integer basis is maximal
  because -23 is squarefree. Thus the Euler factor of zeta_K
  at 23 is (1-23^(-s))^(-2), with one ramified degree-one prime.
- C(t) has three simple roots 0,10,12 mod 23, so 23 splits
  completely in its cubic field (C is irreducible by the
  rational root test and 23 does not divide its discriminant).
  Its corresponding local Euler factor is (1-23^(-s))^(-3).

The second factor describes an actual second cycle at 23:
the roots lift uniquely to Q_23 and are permuted by
g(t)=(t^2-29)/4 as 0 -> 10 -> 12 -> 0 modulo 23.
Their product is -23, so the return multiplier is -23/8.
It is attracting at 23 with valuation 1, but it is not a
second rational cycle. The rational cycle has multiplier
35/8, a unit at 23 of residue order 11. Moreover
35^11-8^11 is -23 modulo 23^2. Applying
[the tube-lifting lemma](../multiplier35_8_mixed_radix_periods_20261203/README.md)
gives two exact 33-cycles modulo 529 in the rational tubes,
besides the original period 3. They contain 16 and 22,
respectively. The two multipliers sum to 3/2, the slope of
one signed odd Collatz shortcut; this is a scalar identity,
not a conjugacy.

## The A/B/C staircase picks an orientation

Use the [canonical stripe word](../ferrers_zeckendorf_stripe_lanes_20261203/README.md)
with alpha=(3-sqrt(5))/2. Its circle arcs in increasing
order are B=(0,1-2alpha), C=(1-2alpha,1-alpha),
A=(1-alpha,1). For any step h, look at positions n,n+h,n+2h.
If all three colors occur, their cyclic order is forward
(ABC up to rotation) if {h alpha}<1/2, and reverse otherwise.
Indeed the three phase samples go around the circle without
a wrap in their unwrapped displacement of length 2*delta
when 0<delta<1/2; for a larger step read it as a negative
step of size 1-delta. The disjoint ordered arcs inherit
the cyclic order of the sampled points.

At step h=23, delta=23alpha-8>1/2. The only all-distinct
words are BAC, CBA, ACB and their exact phase intervals are

    BAC : (0, 18-47alpha)
    CBA : (1-2alpha, 18-46alpha)
    ACB : (1-alpha, 19-48alpha).

Endpoint membership for the integer orbit is immaterial
(the cuts here are at negative multiples of alpha).
Irrational equidistribution gives density
53-138alpha=69sqrt(5)-154, about 0.2886904475.
If A=-7, B=5, C=-1 name the phases in numerator coordinates,
these successful triples read the dynamical cycle backwards:
read in reverse to recover its arrows. A raw advance by 23
is not a semiconjugacy, since many triples repeat a color.

## The actual order-23 symmetry and cost polynomial

The [Conway group order](https://academic.oup.com/imrn/article/2020/21/7873/5113498)
and [Monster ATLAS](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M/)
include 23. The latter explicitly lists the subgroup 2^(1+24).Co1,
so there is a real group-theoretic connection independent of
the numerical coincidence. The Leech lattice is rank 24, not
23. Any order-23 lattice isometry has characteristic polynomial
(x-1)^2 Phi_23(x) on the rational lattice space: a nontrivial
root requires all 22 primitive roots in its rational block.
This does not identify those directions with the rational
three-cycle, and the Monster's representations are not being
identified with the Leech lattice representation.

For an exact mixed-radix prefix put b_j=1+d/j and
P(x)=product_j [b_j]_x, with [b]_x=(1-x^b)/(1-x).
Its exact cyclotomic product is

    P(x)=product_(m>=2) Phi_m(x)^E_m,
    E_m=#{j:m divides b_j}.

This is stronger than the product at x=1: Moebius inversion
recovers the multiplicity of each exact radix b as
sum_(a>=1) mu(a)*E_(ab). The order of the radices is not
recovered. At x=1, only prime-power cyclotomic factors
contribute, so v_p(P(1))=sum_(a>=1) E_(p^a). For x inside
the unit disk the corresponding log coefficients are
[x^n] log P = (k-sum_(b_j|n) b_j)/n.

Within the seven-radix family d=420m, the first dimension
that admits the Leech nontrivial spectral factor Phi_23
is d=1260. Its fifth radix is 253=11*23, and this is the
only radix divisible by 23 there. The condition
(420/j)m=-1 mod 23 is enough to check minimality and
multiplicity. The same Phi_23 is present, but there is no
asserted lattice action on the cost enumerator.

## Where an Euler product really lives

A cyclotomic product tracks zeros of an additive cost
polynomial. A genuine Euler product is multiplication of
local factors indexed by primes. With independent valuation
digits, weighting n by z^Omega(n) gives
sum_n z^Omega(n)n^(-s)=product_p(1-z p^(-s))^(-1)
in its absolute convergence domain. This works because
Omega is completely additive under multiplication.
For the actual cost polynomial one can refine a composite
radix by [uv]_x=[u]_x[v]_(x^u), but that retains the place
weight, so it is not a prime-independent product under
the original unweighted digit cost. In this example the
two important genuinely prime-local products are on the
norm fields, and the 23 Euler factors distinguish those
fields even when the same numeral labels three other models.

Replay: node check.js.
