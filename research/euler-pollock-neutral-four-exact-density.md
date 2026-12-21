# The neutral four-leg Pollock chart has quadratic density growth

This fills the critical arity between [the exact 27 and 125 three/five-leg densities](https://github.com/eliottcassidy2000/math/blob/df24696037edf95603cac5f947cfa577b63f8f16/research/shannon-27-125-central-cubic-three-five-density-contrast.md). Although the central branch has neutral weight at four, the full density is not bounded: it grows quadratically because the product chart has three independent valuation registers.

Let D_(p,4)(r) be p^(−2r) times the number of four-tuples modulo p^r whose sum and cube sum are zero. Eliminate the fourth slot as −x−y−z. The cube sum is
    −3(x+y)(x+z)(y+z).
For any odd p, the three displayed linear forms are independent integral p-adic coordinates: their transformation determinant is −2. In centered coordinates they are precisely the three signed pair sums of the K4 matching frame, each opposite pair sum being its negative. In particular the coordinate carrying the marked factor is not an unlabelled fourth slot.

Write R=max(0,r−v_p(3)). Three independent Haar coordinates over Z_p have independent valuations A,B,C with P(A=k)=(1−p^−1)p^−k. The needed condition is A+B+C≥R. The total density (after the linear elimination) is p^r times that probability. Put t=1/p. By stars and bars the tail is
    P(A+B+C≥R)
    = t^R [1+R(1−t)+binom(R+1,2)(1−t)^2].
For instance this follows by summing (1−t)^3 binom(k+2,2)t^k for k≥R, using the three elementary geometric-series moments, or checking the difference of consecutive tails. Therefore
    D_(p,4)(r) = p^(r−R)[1+R(1−1/p)+binom(R+1,2)(1−1/p)^2].
This is valid for r=0 as well, and includes the extra ternary digit from the factor 3. At the actual cubic depth r=3, the density is 11 at p=3 and 181/25 at p=5.

The full three-to-five comparison therefore has a genuine middle regime: exponential normalized growth in the linked ternary three-leg model, exact quadratic growth at four for every odd prime, and bounded density on the linked quinary five-leg model. The quadratic term is not predicted by merely tracking the central chart weight p^(4−m). No positivity, height control, or integer representation conclusion follows.
