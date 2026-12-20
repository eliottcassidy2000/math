# After-span conditional CRT wheel: an exact Bernoulli factorization

For a fixed initial phase leaving j named holes, the after-span wheel's missing-count law is **exactly Poisson-binomial** at every finite cutoff. This is a representation of the count, not independence of the named holes. It need not apply to a mixture over initial phases.

Let f(z) be the probability generating polynomial. A draw with denominator d=p-k, where k is the number of protected marks, gives g(z)=f(z)+(1-z)f'(z)/d. Here d is an integer at least j because all offsets are distinct modulo p. In the variable w=1-z, put F(w)=f(1-w), and form H(x)=x^d F(1/x). Start with f(z)=z^j. Inductively if f has only nonpositive roots, F has roots at least 1; H has all roots in [0,1], with extra zeros at the origin to pad degree to d. If G(w)=g(1-w), then

    x^(d-1) G(1/x) = H'(x)/d.

By Rolle, the derivative has all roots in [0,1]. Reversing again gives only roots at least 1 for G (roots at zero in the derivative become missing degrees), hence only nonpositive roots for g. Normalizing g(1)=1 gives factors 1-theta_i+theta_i*z with theta_i in (0,1]; pad by zeros to j factors. The argument also extends to fractional activation: d may then be real, but the same derivative argument applied to x^d F(1/x) on (0,1] gives the roots, including the interval from zero to the first positive root when d>deg F.

Consequences: writing lambda=sum theta_i, the exact completion probability satisfies

    P(U=0) = product_i (1-theta_i) <= (1-lambda/j)^j <= exp(-lambda).

The first inequality is AM–GM, so the sign of the Poisson overestimate holds *at every finite cutoff*, not just in the Gumbel window. Writing sigma²=Var U, the moment deficit lambda-sigma² equals sum theta_i². Once theta_max<1 one has the exact nonnegative expansion

    -log P(U=0) - lambda = sum_(r>=2) sum_i theta_i^r/r.

Thus higher correction terms never cancel in the log; they are power sums of the split Bernoulli parameters. The named holes themselves still compete for one prime phase per draw. This refines the [signed second-order wheel law](https://github.com/eliottcassidy2000/math/blob/20307082178bfcf57319bfdd054009366ab688b6/research/gilbreath-after-span-wheel-signed-poisson-correction.md) without making any assertion about actual primes.
