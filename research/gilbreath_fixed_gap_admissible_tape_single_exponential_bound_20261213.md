# A single-exponential length bound for fixed-gap admissible tapes

Let A={a_1<...<a_n} be an integer tuple missing a residue class
modulo every prime, and assume all its gaps are at most G. Then

    n <= C exp(2G)

for a universal constant C. The same bound, with at most another factor
2, holds for an actual block of consecutive primes with gaps at most G.
It is not an estimate of their typical run length or a proof of
Gilbreath. It turns the existential fixed-cap cutoff in the
[erased-switch gluing problem](https://github.com/eliottcassidy2000/math/commit/d2b9aac766cdab99eee15ce8b841dc5a19e5da95)
into a single-exponential bound in the cap.

## Short proof

Put D=a_n-a_1, S(α)=sum_{x in A} exp(2π i αx), and choose
Q=floor(sqrt(n)). For each squarefree q<=Q, pick c mod q by CRT so
its component modulo each p|q is a missed class. Then every x-c is
a unit mod q, so its Ramanujan sum c_q(x-c) equals mu(q). Hence

    sum_{(h,q)=1} exp(-2π i ch/q) S(h/q) = mu(q) n.

Cauchy–Schwarz implies sum_{(h,q)=1}|S(h/q)|² >= n²/phi(q).
This includes q=1 with the frequency 0. Distinct reduced Farey
fractions through Q have circular separation at least 1/Q².
The [Montgomery–Vaughan additive large sieve](https://doi.org/10.1112/S0025579300004708)
then bounds the energy over all such fractions by (D+1+Q²)n. So

    n sum_{q<=Q} mu(q)^2/phi(q) <= D+1+Q².

The reciprocal totient sum is log Q+O(1), with absolute error. One
way to see this is to convolve 1/n with the multiplicative h satisfying
h(p)=1/(p(p-1)), h(p²)=-1/(p(p-1)), and h(p^j)=0 for j>=3.
Both sum |h| and sum |h| log(n) converge and sum h=1. Summing the
harmonic factor now gives the estimate with bounded error.
Since D<=G(n-1) and Q²<=n, it follows that log Q<=G+O(1).
Taking Q proportional to sqrt(n), rather than sqrt(D), avoids a
spurious log(G) term in the exponent.

To treat actual prime blocks, take the latter floor(n/2) primes.
Each of those primes exceeds sqrt(floor(n/2)), by its index alone,
so this latter block omits 0 modulo every prime needed in the proof.
Apply the result with its own cardinality and the same G.

## Use and limit

In a fixed-cap switch bank, every successful corner has the same number
of labels. Above this bound no corner is admissible, regardless of how
many settings or arithmetic clocks there are. This constrains the
input width for both existence and counting, but it does not assert
polynomial dependence on G, nor identify the optimal exponential rate.
It also explains why a proof at each fixed G must still control the
interaction between higher caps and the growing depth in the original
conjecture.
