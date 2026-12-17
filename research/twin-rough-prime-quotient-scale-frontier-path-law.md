# Set the live-prime threshold by the named quotients, not by X

The [visibility ceiling](https://github.com/eliottcassidy2000/math/blob/980dee235d2a37bef04217bba73abc478ed28687/research/twin-chowla-live-prime-visibility-ceiling-short-shores.md) correctly says that a whole-number threshold above X^(39/76) leaves no two-live rows at the 37/38 frontier. The graph analysis does not actually need a whole-number threshold. The named factors can be divided out before applying the one-large-prime test.

Fix an odd q, a named root with u=gcd(q,r), v=gcd(q,r+2), and odd n in (X,2X] in that root. For fixed u,v put B=(2X+2)/min(u,v). Freeze primes dividing q and primes at most Y, where

    Y > sqrt(B),   2qY ≥ X.

Select any deterministic subset of rows having at least one live prime. This may include precisely the rows passing both quotient-squarefree gates. Then:

1. After freezing, each shore has at most one live prime, of exponent one. Indeed the relevant integers are n/u and (n+2)/v, bounded by B; primes dividing the removed factors are frozen.
2. Each live prime appears at most once on each shore in the named root. The exact same modulus 2qp controls its occurrence, because a live prime p is coprime to q.
3. Consequently the established [path/cycle law](https://github.com/eliottcassidy2000/math/blob/203f5c412b8c4bd86d82e1b60aa4ea57d569ab3c/research/twin-rough-double-live-exact-cycles-and-girth.md) and [two-cap parity law](https://github.com/eliottcassidy2000/abstract-structures/blob/415334edf5f0636211fd221fcfe5e68f03d6c6d3/research/twin-chowla-one-live-prime-capped-path-law.md) both apply at this lower threshold. In particular for weighted sum S of the live readings, conditionally on any frozen signs,

       Pr(|S|≥s) ≤ 2 exp(−s²/(4 Σ w_n²)).

For this universal constant, expand the exact product of cosh factors and one signed tanh product per closed or doubly capped component. Each such product has at least two distinct rows, so its absolute value is at most t²|w_iw_j| for any two of its rows. Use disjointness of the components, |w_iw_j|≤(w_i²+w_j²)/2, log(1+z)≤z for z>−1, and log cosh x≤x²/2. This bounds the log moment-generating function by t² Σw_n² for either sign of t.

At the curved frontier the smaller named factor is X^(9/19+o(1)); hence sqrt(B)=X^(5/19+o(1)), and q=X^(37/38+o(1)) makes the CRT spacing automatic at that scale. For instance Y=X^(1/3) satisfies both inequalities, while still lying strictly below **both** quotient scales. There is no size obstruction to two-live rows at this threshold. This extends the scope of the conditional random graph law, not the high-threshold girth conclusion: that separate bound used the full cofactors n/p and (n+2)/p. Nor does this prove how many rows are live in any moving root or bound the complementary doubly smooth sector.
