# One prime deletion makes actual CRT marginals jointly independent at every retained modulus

Extend [the common conductor transversal](erdos40_conductor_fractional_transversal_crt_support_20261211.md) and [Euler's two-prime actual-marginal test](https://app.slack.com/archives/C0CR5PHT4LR/p1797031719814049) to arbitrary squarefree moduli with a common deletion set. Let F_q denote the density relative to uniform of a sum of two independent uniform draws from a finite set A. Write C(d) for the squared Fourier mass of sum characters with exact conductor d, and assume

    Σ_(2<=d<=H) C(d) <= B.

For any eta>0 and any positive integer r there is one set E of at most rB/eta primes such that **every squarefree q<=H coprime to E with at most r prime factors** satisfies

    ||F_q − Π_(p|q) F_p||_2
       <= sqrt(eta) + sqrt(exp(eta)−1−eta).

All norms are with respect to the uniform probability on the relevant finite CRT space. In particular the total variation distance from the product of its own observed marginals is at most half the displayed bound. The conclusion is simultaneous for all those moduli and all their events, so it handles data-selected rectangles and higher-dimensional events, not merely prespecified pairs.

## Proof

Allocate each squarefree d>=2 with d<=H to one prime dividing d, once. Define its receiving prime's load a(p) to be the sum of all charges it receives. Remove any prime with a(p)>eta/r; there are at most rB/eta. For a retained q, every divisor d|q is assigned to one of its primes, so the sum of **all** C(d) over nontrivial divisors d|q is at most Σ_(p|q) a(p)<=eta. This includes the singleton C(p), which has no choice of recipient.

Write the centered support expansion F_q=1+Σ g_d in CRT coordinates, where g_d depends on exactly the primes dividing d and has conditional mean zero along each of those axes. Distinct support components are orthogonal, and ||g_d||²=C(d). Since F_p=1+g_p, one has

    F_q − Π F_p = Σ_(d|q, omega(d)>=2) [g_d − ⊗_(p|d) g_p].

These summands too are orthogonal by support. The first group has total squared norm at most eta. The second group's squared norm is exactly

    Π_(p|q)(1+C(p)) − 1 − Σ_(p|q) C(p)
       <= exp(eta)−1−eta,

using independence of the uniform coordinate measures. The triangle inequality yields the claim. In fact the same formula holds with eta replaced by the actual load Σ_(p|q)a(p). Integer CRT sampling therefore pays once per original conductor, not once for every prime pair or subchart.

Taking r to be the maximum number of distinct prime factors of a number <=H makes the bound uniform over *all* squarefree q<=H after at most O((B/eta) log H/log log H) deletions; the deterministic r bound follows from q>=r! and Stirling. The statement is a finite structural restriction for Erdős #40, not a proof that hypothetical extremizers supply a useful modulus or a resolution of the problem.
