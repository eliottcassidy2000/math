# A zeta-distributed order quotient in periodic Collatz content

**PROVED**, for period-end prefixes of any fixed finite controller.
This extends the archived
[periodic content chart](session114_continuation_symmetry_20261030/collatz/PERIODIC_CONTENT_RATES.md)
in a different direction: instead of fixing a prime and measuring its
return clock, sample **all primes** with their logarithmic weights.
No Collatz convergence claim is made.

For a nonempty positive valuation word w, write its accelerated affine
map as F_w(x)=(P x+B)/Q with P=3^length(w), Q=2^sum(w), and B>0.
Let g_k be gcd of the multiplier difference and translation numerator
for w repeated k times. For every prime p dividing g_k, write
t_p=ord_p(P/Q) and weight the pair (k,p) by v_p(g_k) log p.
These primes are different from 2 and 3, and t_p divides k.
Normalize the weights over 1<=k<=N to a probability.

**The limit.** The quotient k/t_p converges in distribution to
```text
Pr(quotient=j) = 6/(π² j²),  j=1,2,....
```
Jointly, k/N has limiting CDF u² for 0<=u<=1 and is independent
of that quotient in the limit. In particular, primes with order at
most T contribute O_w(N T + N log²(2N)) total log mass, whereas
all prime factors contribute asymptotically (log max(P,Q))N²/2.
Replacing order<=T by prime<=T gives the same upper bound.
A fixed bank, or even primes up to N^θ with fixed θ<1, misses
asymptotically all the aggregate logarithmic content.

## 1. Exact geometric-series factorization

Writing S_k=(P^k−Q^k)/(P−Q)>0, composition gives
F_w^k(x)=(P^k x+B S_k)/Q^k. Hence
```text
g_k = gcd(|P−Q|,B) S_k.
```
Both 2 and 3 are coprime to P^k−Q^k. For p of order t and
p|P^k−Q^k, the elementary odd-prime lifting-the-exponent identity
gives v_p(P^k−Q^k)=r_p+v_p(k/t), where r_p=v_p(P^t−Q^t).
The term v_p(k/t) contributes at most log k when summed over
all primes with weights log p, since k/t is a divisor of k.
The numerator correction replacing P^k−Q^k by g_k is supported on
P−Q with total absolute log cost at most log|P−Q| per k.
Both bounds remain valid when restricting the set of pairs sampled.
In particular if C=max(P,Q),
```text
sum_(k<=N) log g_k = (log C)N²/2 + O_w(N).
```

## 2. The exact order shell

Write Φ_t(P,Q) for the homogeneous cyclotomic factor.
Its logarithm is φ(t) log C+O_w(1): use the Möbius product for
the factors C^d (1−(min(P,Q)/C)^d), and note absolute
summability of the logarithms of the second factors over d>=1.

The order-t priming contribution satisfies
```text
sum_(p: t_p=t) r_p log p = φ(t) log C + O_w(log(2t)).
```
Indeed for a prime of order f, its valuation in Φ_t(P,Q) is zero
unless f divides t. When t=f m, the Möbius valuation sum reduces to
sum_(e|m) μ(m/e)(r_p+v_p(e)). This is r_p at m=1, one if m is
a positive power of p, and zero otherwise. Every extra prime
in the cyclotomic factor therefore divides t, with exponent one,
so their total weighted log is at most log t. This argument
does not assume unproved prime distribution or primitive divisor
abundance.

## 3. Time and order together

For quotient j and k<=uN, the leading contribution is
log C times sum_(t<=uN/j) φ(t). The shell error, lifting error,
and numerator correction together are O_w(N log(2N)), for fixed
j, uniformly in u. Using sum_(t<=x) φ(t)=3x²/π²+O(x log(2x))
gives normalized limit 6u²/(π² j²). The totient sum follows by
inserting φ(t)=t sum_(d|t) μ(d)/d, summing inner integers, and
using sum μ(d)/d²=1/ζ(2). Since the limiting masses over j sum
to one, there is no loss of mass as j→∞; the joint independence
follows from the product u² times the quotient probability.

For the small-order bound, each t<=T contributes in at most
floor(N/t) periods. Bound its leading priming weight by
t log C, and sum the order-shell errors
O_w(sum_(t<=min(T,N)) (N/t) log(2t)). Lifting errors are
O(N log(2N)). Finally t_p<=p−1 proves the corresponding
small-prime suppression, with the same (not asserted optimal)
error term.

## Scope and finite control

The calculation is for full repeated-word endpoints, not an
average over intermediate phases and not for a moving controller.
It explains an order-of-limits issue: each fixed prime has a
well-defined return frequency in the archived theorem, while
aggregate content grows chiefly on primes whose order itself grows
with the period horizon. The logarithmic weight and the period-end
mark are both load-bearing.

Exact trial factorization tested the endpoint identity and assigned
orders for (P,Q,B)=(3,2,1) through 14 repeats and (9,8,5),(9,4,5)
through 7 repeats, checking 65 prime occurrences. The finite checks
are not used for the limit.
