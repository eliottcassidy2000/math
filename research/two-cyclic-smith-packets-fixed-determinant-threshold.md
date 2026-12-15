# Two cyclic packets with fixed determinant: exact rank–width frontier

The [unrestricted two-packet frontier](https://github.com/eliottcassidy2000/math/blob/b49d9d3895a66ff51850ef7f52ed056cb939b493/research/two-cyclic-smith-packets-exact-rank-width.md) keeps only rank. Here retain the sum of the Smith exponents as well, following the [four-fold fixed-determinant census](https://github.com/eliottcassidy2000/math/blob/e980a4014c9422a3147effd0757843f2d0a9fd9f/research/folded-smith-double-box-rank-fixed-determinant-frontier.md).

Let r<s, g=gcd(r,s), n≥2, and let each rank-n exponent multiset lie in [0,E]. The two packets give the exact residue histograms mod r and s, for instance by the carry-free radix procedure in the first link. The first width permitting a collision *at some common exponent sum* is:

```
r divides s:                            s+1;
r does not divide s, g≥2, n≥2r/g:       r+s−g+1;
all other cases:                        r+s.
```

At rank one the exponent sum already specifies the whole spectrum, so no collision exists. The theorem concerns ambient rank, with common exponents permitted; it does not assert the same frontier after cancelling every common exponent.

## Proof

Write P(x)=Σ c_j x^j for the signed exponent difference. Equal ranks are already forced by the packet folds; equal determinant requires P'(1)=0. For r not dividing s, the folds say
```
P = LQ,     L=(x^s−1)(1+x^g+⋯+x^(r−g)).
```
Here L has a simple root at 1, hence Q(1)=0. Before width r+s−g+1 no nonzero Q can fit. For r+s−g+1≤E<r+s, deg Q<g, so the translates of Q in the geometric sum are disjoint; multiplying by x^s−1 makes two disjoint, opposite blocks. The positive mass of P is exactly (r/g)||Q||₁. A nonzero integer Q with Q(1)=0 has ||Q||₁≥2. Thus no rank below 2r/g can collide inside that middle width interval. If g≥2 and rank is at least 2r/g, Q=x−1 attains the first width. Finally (x^r−1)(x^s−1) has a double root at 1 and positive mass two, so r+s always works. If r divides s, the packet condition is just x^s−1 dividing P. One more degree is necessary for determinant and (x^s−1)(x−1) achieves it at rank two. Common padding realizes larger ambient ranks.

For example periods 4 and 6 first collide at width 9 at rank four, but remain distinguishable through width 9 at rank three; the rank-three first collision is width 10. The middle-width witnesses can be interpreted as a one-step difference of the shorter unconstrained collision. The determinant then cancels exactly, but it doubles the minimum multiplicity needed in the intermediate range.

Checked both sides of the cutoff by complete multiset enumeration for 200 finite combinations using r≤5, s≤8, and 2≤n≤5. This is a theorem about two folded observations, not width bounds on the actual Lean quotient.
