# Same seed packet, original-wall continuation and all weighted gain phases (one shot)

2026-12-25. Uses the pinned Plasma [summed profile equidistribution theorem](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/ballot_continuations.tex#L100-L164), the [reset-checkpoint transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1798226959603399), and the [physical gain moment comparison](https://github.com/eliottcassidy2000/math/commit/87408029245f743f6a7a6a5ffdd7073275e83998). The reset experiment checks a new base. This result instead keeps the original start as the wall across the continuation.

**Theorem (conditional on the stated Plasma profile theorem).** For each fixed q>=0 there exists c_q>0 such that, uniformly over all integer X>=2 and 0<=s<=c_q m, the average over the SAME initial packet of 2^m starts satisfies
```
2^(-m) sum_(X<=x<X+2^m) 1_{T^j(x)>=x for all j<=m+s} [T^(m+s)(x)/x]^q
 = (1+O_{q,A}(m^-A)) E_fair[ 1_{Z_j>=0 for all j<=m+s} exp(q beta Z_(m+s)) ]
```
for every A>0, where beta=log3, alpha=log2/log3 and Z_j=s_j-alpha*j. Here the right side uses m+s independent fair bits, whereas the left samples only 2^m physical starts. In particular q=0 gives first-descent survival probability for m+s steps in a packet with just m initial seed bits. This is a one-shot continuation, not an iterative result on the same surviving starts. It does not assert global convergence.

## Tilted profile bookkeeping

Let theta*=log(alpha/(1-alpha))/beta and rho=(1+3^theta*)/2^(theta*+1).
Use a constant Bernoulli tilt p and parameters R,delta as follows:
```
q <= theta*:  p=alpha, R=rho, delta=log(alpha/(1-alpha))-q beta >=0.
q > theta*:   p=3^q/(1+3^q), R=(1+3^q)/2^(q+1), delta=0.
```
For a word of length m, fair probability times multiplier^q is exactly its probability under p times R^m exp(-delta Z_m). The profile Pi of a fixed spacing-3 pairing across the m positions determines Z_m=h. The event E_m of nonnegative counts is a count event, so the source theorem gives for s<=b(p)m
```
D_pi = sup_(a mod2^s) |2^s P_p(E_m, Pi=pi, T^m(x)=a mod2^s) - P_p(E_m,Pi=pi)|,
sum_pi D_pi = O_A(m^-A).
```
Use I=[0,1) in the theorem, K=0. Its uniform constants allow arbitrary translated initial dyadic packets. The full future s-letter word is fixed by the output residue a, so the continuation condition from the *original* start is exactly h+Z'_j>=0 for every j<=s, with h the marked profile height.

For given h, let
```
W_s(h;q)=E_fair[exp(q beta Z'_s); h+Z'_j>=0 all j<=s]
       = R^s exp(delta h) E_p[exp(-delta(h+Z'_s)); survive from h]
       <= R^s exp(delta h).
```
Multiplying the profile error by this future average (rather than using a trivial bound on each individual weight) cancels the first leg's discount exp(-delta h). Therefore the absolute error between the physical-word weighted average and the ideal independent m+s-word weighted average is at most
```
R^m sum_pi exp(-delta h) D_pi W_s(h;q)
 <= R^(m+s) O_A(m^-A).
```
The ideal main term is at least c_q R^(m+s)/(m+s+1)^(3/2) by the killed-walk bound at q<=theta*, and by positive-drift survival for q>theta*. Absorb the polynomial denominator using the arbitrary power A. This is why rare continuation words and even high gain moments are retained. The first profile height is not discarded: the second wall is -h, not zero.

## Transfer to literal numerical trajectories

Let n=m+s. The two-log mechanical cutoff guarantees symbolic/actual first-descent equality for all starts above a fixed polynomial in n. On actual survivors the log gain correction is bounded by n/(3x); on any start T^n(x)/x <= (3/2)^n(1+1/x). Choose c_q small enough that
```
(1+c_q) log((3/2)^q/R) < log 2,
```
possible because (3/2)^q<2R for every fixed q. Also require c_q<=b(p) from the source. For any sufficiently small epsilon>0, discard starts <=exp(epsilon m). This covers the whole polynomial cutoff. The discarded physical AND symbolic total weighted probabilities are bounded by
```
O_q(exp(epsilon m) (3/2)^(q n) / 2^m).
```
By the strict gap inequality this is exponentially small relative to the ideal main term. Remaining starts have exact indicator agreement and termwise relative gain error O_q(n exp(-epsilon m)). Hence the symbolic superpolynomial relative result transfers to actual gains. Setting q=0 handles the normalizer; all moment phases thus also transfer on these shorter packets.

## Relation to survivor transport

The first profile theorem, not an unsupported independence assumption, performs the one-shot extension. For q=0 this improves the reset calculation: conditional on survival through m, the original-wall additional survival probability is asymptotic to p_(m+s)/p_m, retaining the arithmetic phase prefactor, not p_s. The endpoint law is still not a rule for iterating on the selected survivors. The continuation consumes the available guaranteed profile range; a second application would need its own physical measure/entropy hypothesis.

Archive connections:
- [Partial-bit ranking](https://github.com/eliottcassidy2000/math/commit/4c8081701ca00fdb8a348b26015263736a04f915): endpoint residue read remains tied to actual parity word.
- [First-return isolation](https://github.com/eliottcassidy2000/math/commit/ea527990b8322a229b4172e00a4cfc023ce7ab9f): first wall and renewed wall are different events.
- [Lattice/ballot diagonal](https://github.com/eliottcassidy2000/math/commit/41b8068f0680795be7771abd37aeed6de16f6ca5) and [moment-tail decomposition](https://github.com/eliottcassidy2000/math/commit/eb365f33823562e249ac53b0e32b43e9775f7301): the exact critical tilt preserves the profile-specific height and changes the cost of future words.
- [Two logarithms](https://doi.org/10.1515/crll.1993.442.19): the exceptional cutoff is a polynomial, charged before comparing moments.
