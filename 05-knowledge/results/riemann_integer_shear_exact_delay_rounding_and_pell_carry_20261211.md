# The exact finite-shear coefficient has a parity carry and a Pell carry

The [sharp quadratic-delay estimate](https://github.com/eliottcassidy2000/math/blob/745eaee29a9def9bd6367cd8edb1d3afc7cd86ec/05-knowledge/results/riemann_collective_integer_shear_sharp_quadratic_delay_coefficient_20261211.md) leaves a bounded rounding term for equally spaced unit-slope banks. That last term is exact when the bank has s+1 marks with s≥16. At step D=2, the exceptional carry occurs on precisely the two Pell sequences within that range.

Fix D≥2 and define C_(D,s) as the liminf over integer widths T of the smallest (DT²−n)/T among all-distinct unit-slope banks with offsets 0,D,…,sD. Set

    M=max_(integer 0≤r≤s) [D r(s−r)−2r],       a₀=ceil(M/2).

Then

    C_(D,s) = 2D(a₀+χ)+Ds−1,

where χ is 0 unless M is even and at least one of the following holds:
* D is odd, s is even, and a₀ is even;
* a₀ = D r(s−r)−r for some integer r∈[0,s].

In either exceptional case χ=1. This is an exact liminf coefficient, not a statement that a bank attaining it exists for every sufficiently large T.

## Why the frame cannot pay for a different secant

Use the notation of the previous proof: the positive integer horizontal step is δ, the sheared ordinates are

    q_r=q₀+r t−Dδ r(s−r),       |q_r|≤a+rδ,

and t is an integer (the difference of two consecutive ordinates plus a known integer). The limiting cost is 2Da+Dsδ−t. At a maximizing r_* for M the endpoint inequality gives

    2a ≥ δM + Π_(r_*)(t−δ),

with Π_r(u)=−ru for u≤0 and (s−r)u for u≥0. Therefore the excess above δ(DM+Ds−1) is at least DΠ_(r_*)(t−δ)−(t−δ). For s≥16, choose r_* nearest s/2−1/D; both distances from the endpoints are large enough that a nonzero integer t−δ costs more than 2D. Likewise δ≥2 costs more than 2D above the δ=1 baseline. The construction below is within 2D, so every optimizing sequence has δ=t=1. With those values all bounds on q₀ reduce exactly to

    M−a ≤ q₀ ≤ a.

In fact the upper constraints follow from the endpoints by convexity and the lower ones are precisely the inequalities 2a≥M when this interval is nonempty.

## Exact unit feasibility and the last bit of rounding

For δ=t=1 set h=1−D(s−1). The modulus and shifted slope magnitudes have the identity

    n=D X(X−1)+Xh+q₀
     =(X−r)[D(X+r−1)+h]+q_r,
    q_r=q₀+r−D r(s−r).

A necessary condition is q_r≠0 for every r; otherwise a slope magnitude of order X divides n. For primes dividing D the slope magnitudes are units, since h≡1 mod D. For every other odd prime dividing some nonzero q_r, that quadratic has at most two residues r, so it forbids at most two CRT choices for X. If D is odd, the binary exception is exactly h even and q₀ even: then every q_r is even and r=0,1 forbid the two choices for X. If h is odd, at most one r mod 2 is a root; if h is even and q₀ is odd there are none. Thus these two conditions are also sufficient by CRT. The parity obstruction is precisely the first bullet in the theorem.

At a=a₀ there is one candidate q₀=M/2 for even M, and two consecutive candidates for odd M. When the parity guard applies, any odd candidate automatically makes every q_r odd and nonzero. Without the guard, at most one integer q₀ in [M/2−1,M/2+1] is forbidden by a zero. Indeed a root r for a value in that range must lie outside [s/3,2s/3]: throughout the middle third, D r(s−r)−r≥2Ds²/9−s>M/2+1 for s≥16. For two distinct possible root indices their values differ by

    (r−r') [D(s−r−r')−1].

On one side of the middle third the bracket has magnitude at least Ds/3−1; on opposite sides |r−r'|≥s/3 and the integral bracket cannot be zero. Thus no two distinct forbidden values fit in the three-unit neighborhood. It follows that odd M always works at a₀. Even M works unless its single candidate fails, in which case the interval widens by one at a₀+1 and an admissible candidate always exists. Since with δ=t=1 the objective is 2Da+Ds−1, this proves the exact carry formula.

## The Pell specialization at D=2

Here M=2 floor((s−1)²/4) is always even and there is no mod-two obstruction. The zero condition is q₀=r(2s−1−2r), with q₀=floor((s−1)²/4). Its discriminant is 2s²−1 for odd s and 2s²+1 for even s:

    odd s:    t²−2s²=−1,
    even s:   t²−2s²=+1.

Whenever the discriminant is a square, one of (2s−1±t)/4 is an integer in range, since both 2s−1 and t are odd and one sign gives divisibility by four. Thus precisely these Pell widths pay the extra 4T on the liminf slack scale. For example s=29 has M=392 and q₀=196, which is hit by the forbidden quadratic; adjacent nonexceptional widths pay only the ordinary rounding. The exceptional set is infinite, but the cost is a bounded carry rather than any new power of s.
