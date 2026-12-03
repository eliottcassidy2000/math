# Three phases, finite-shell periods, and typical mixed-radix budgets

## The multiplier and what actually repeats

Use g(t)=(t^2-29)/4 with the marked orbit -7 -> 5 -> -1 -> -7.
The return F=g^3 has derivative lambda=35/8 at every marked
phase. [Previous norm-50 phase collision](../norm50_rational_cycle_phase_collision_20261203/README.md)
and [older rational order-six lift](../../../01-canon/theorems/THM-4146-rational-three-cycle-order-six-lift-horizontal-divisor-fibre-firewall.md).
The rational cycle is classical; see
[Morton and Raianu](https://arxiv.org/abs/2105.07435).

- With (p,q,r)=(2,5,7) in the prior {p,p^3,p^2qr} language,
  lambda=qr/p^3 moves upward once in the q and r valuations and
  downward three times in p. Its valuation vector is (-3,1,1)
  and the old divisor box has top 140. This is an exact valuation
  dictionary, not a claim that the old 36-incidence count was a
  dynamical orbit. See [the divisor reflection](../divisor36_collatz_cubic_lift_20261129/README.md).
- lambda-1=27/8 is the linear coefficient of three successive
  odd shortcuts x -> (3x+1)/2; their affine constant is 19/8
  (and -19/8 for the other sign). It is the derivative of the
  displacement F(t)-t, not the multiplier of F.
- Modular behavior is not Clifford stabilization.
  The order-eight statement below concerns a multiplicative
  residue modulo an odd prime. Real Bott periodicity concerns
  stable module classes and Clifford algebras
  [Atiyah–Bott–Shapiro](https://www.maths.ed.ac.uk/~v1ranick/papers/abs.pdf).
  Here the denominator 8 is a pole at 2, not an eightfold period.

Let ell be any odd prime not 3,5,7, let m>1 be the order of
lambda modulo ell, and suppose v_ell(lambda^m-1)=1.
In the three disjoint ell-adic tubes of the marked phases,
at precision ell^k there is the original exact 3-cycle and,
for each s=1,...,k-1, exactly (ell-1)/m cycles of length

    3*m*ell^(k-s-1)

on points at distance valuation s from a marked phase.
This is an exact local description, not an assertion about
all other finite orbits.

Proof: g moves the tubes cyclically and is invertible within
their finite levels since its derivative is a unit. Write
F(r+u)=r+lambda*u+a*u^2+... around a phase r. The quadratic
coefficient of F^m is a*lambda^(m-1)*sum_{i=0}^{m-1}lambda^i,
zero modulo ell. Thus if v_ell(u)=s>=1, F^m(r+u)-(r+u)
has valuation s+1: the leading term has that valuation and
the remaining terms have valuation at least s+2. Before a
multiple of m the leading linear term in the displacement
has valuation s. Finally if a polynomial H has
H'(x)=d=1 mod ell on the tube and delta=H(x)-x has valuation
v>=2, then H^ell(x)-x is delta*(1+d+...+d^(ell-1))
mod ell^(2v). The geometric sum is ell modulo ell^2 at an
odd prime. The valuation increases by exactly one; iterated
application at H^(ell^j) proves the return length. A shell
has 3*(ell-1)*ell^(k-s-1) points, giving the cycle count.

The exact drivers of 36 and 24 are

    Phi_12(35,8)=35^4-35^2*8^2+8^4 = 13*109717,
    Phi_8(35,8)=35^4+8^4 = 17*88513.

At 13: one 36-cycle modulo 169, containing 6;
one 36 and one 468 modulo 2197, plus the base 3-cycle.
At 17: two 24-cycles modulo 289, one of them containing 10;
two 24 and two 408 modulo 4913, plus the base 3-cycle.
At 43: the prior twenty-one 6-cycles lift to twenty-one
6-cycles and twenty-one 258-cycles modulo 43^3, plus the base.
The old divisor–tiling 36 was an incidence count; this 36
is a different invariant, now realized as an exact orbit length.

At 3, the phases coincide modulo 3 but are distinct modulo 9.
For any of the three phases, Taylor expansion of F(r+u)-(r+u)
has coefficient valuations at degrees 1,2,3,4 at least
3,3,1,1 respectively (degree 1 exactly 3), and all higher
coefficients integral at 3. Therefore v_3(F(r+u)-(r+u))=s+3
when v_3(u)=s>=2. The same iterate argument gives return
length 3^(max(0,k-s-3)) for F on that shell modulo 3^k
and three times that for g. This is a separate resonance.

## Finished digits: a typical-cost theorem, not only the endpoint

Write S_d(j)=binomial(j+d-1,d), and assume j divides d
for j=1,...,k. The ratios 1+d/j are exact radices. Carrying
strictly reduces the cost, so the minimal cost B(N) for
0<=N<S_d(k+1) is exactly its normalized digit sum. Larger
denominations cannot participate. This gives the old maximum
d H_k and also the exact cost inventory

    sum_N x^B(N) = product_(j=1..k) (1+x+...+x^(d/j)).

A uniform target has independent uniform digits in these
ranges. Thus E B=d H_k/2 and
Var(B/d) = sum_(j<=k) 1/(12j^2) + H_k/(6d).
For d=lcm(1,...,k), B/(d H_k) tends to 1/2 in probability;
indeed this conclusion holds for any sequence of common
multiples. So, not just a single worst height: a proportion
tending to one has a superlinear cost along those prefixes.
For normalized centered cost B/d-H_k/2 the limiting law is
the convergent independent sum of uniforms on
[-1/(2j),1/(2j)]. To see this, take any fixed number of
digits first; each normalized digit is a Riemann sum, and
the tail variance is at most sum_(j>J)1/(4j^2) uniformly.
Its variance is pi^2/72 and its characteristic function
is the product of sinc(t/(2j)). This law is not Gaussian
(it has a zero at t=2pi, from its first digit).
For d=420, k=7 the mean is 544.5 and max is 1089 exactly.

## Sorted, cyclic, optional, and signed are different readouts

A sorted list of d given distinct marks supplies one
presentation; a directed triangle permits exactly three
cyclic Hamiltonian starts. An h-site Boolean face surviving
a signed filter contributes (1+x)^h when each remaining
site contributes independently; this premise is important.
At x=1 count all subsets, 2^h. At x=z/h obtain exp(z)
in the limit (equivalently, the corresponding Bernoulli
law has a Poisson limit). The digit polynomial above is
instead counting chains of allowable occupancies, not
Boolean subsets. Its centered limit has a macroscopic
first digit and preserves that distinction.

Finally a full d-cube provides a signed unit edit by the
d-th difference of S_d, while forcing all lower moments
to cancel. For any such equal-budget edit, let P(z) be the
signed index polynomial; then P=(z-1)^d Q and the unit
gap means Q(1)=1. Hence Q(-1) is odd, giving
|P(-1)|>=2^d, so each side needs at least 2^(d-1) terms.
This lower bound concerns the cost of an invariant-preserving
edit, not the number of summands needed to build the target.
Compare [the earlier simplex axis](../pollock_simplex_axis_20261203/README.md).
