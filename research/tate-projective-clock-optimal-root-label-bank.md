# Pricing a Tate clock: a single prime always works, but a bank can cost much less

Start with the full unmarked paired tame system over \(\mathbb Q_p\). A surviving thickness ratio is \(p^{2t}\). A pointwise label on a root of prime-power order \(Q=\ell^b\), \(\ell\ne p\), imposes \(d(Q)\mid t\), where \(d(Q)\) is the least positive \(j\) for which \(p^j=1\) or \(-1\bmod Q\). Independent coefficient marks combine by lcm. This is the [partial-label atlas rule](https://github.com/eliottcassidy2000/abstract-structures/blob/cbb597c7a79870f751bf4b7db7fea5a1c33fd751/abstract-concepts/tate-partial-root-label-projective-order-wild-depth.md).

**Existence.** Every target \(T\ge1\) is realizable by one prime-order label. For odd \(T>1\), take a primitive prime divisor of \(p^T-1\). Its ordinary order is \(T\), so quotienting by sign does not shorten it. For even \(T\), take a primitive prime divisor of \(p^{2T}-1\); its ordinary order is \(2T\) and the sign quotient gives exactly \(T\). The exceptional cases of [Bang–Zsigmondy](https://www.jstor.org/stable/2007263) are bypassed by this choice: the exponent 2 never arises and the exceptional exponent 6 for base 2 would require using \(2T\) at odd \(T=3\), whereas we use \(2^3-1=7\). For \(T=1\), use 2 if \(p\) is odd and 3 if \(p=2\) (or use no mark). This is existence, not an efficient size bound for the prime.

**Exact price.** Use the product of the label orders as a multiplicative cost; this is also the modulus assembled by CRT after duplicate coefficient primes are removed. It is not a price for the degree of the complete field extension or the time to probe it. For an exact target \(T\), consider only prime powers \(Q\mid p^{2T}-1\), compute \(d(Q)\), and retain those with \(d(Q)\mid T\). This list is complete: an admissible mark satisfies \(p^T=\pm1\bmod Q\). Its lcm can be optimized by a finite shortest-path problem on divisors of \(T\), starting at 1. Each candidate \(Q\) moves state \(D\) to \(\operatorname{lcm}(D,d(Q))\) at multiplicative cost \(Q\); drop self-transitions. If a path uses the same prime twice, delete all its smaller powers, since reduction shows their projective orders divide the one for its largest power. Thus this recurrence minimizes the product over genuine coefficient banks, not only an abstract relaxation. It also works for arbitrary nonnegative per-mark costs increasing with the marked order within a coefficient prime, with addition replacing multiplication.

## Sharp example: \(p=3,\ T=40\)

This is the thickness exponent clock modulo 80. The optimum bank is **17 and 11**, of product **187**, instead of the example 25 and 32 (product 800). The smallest single prime-order label is **14401**; reducing mark count to one does not minimize its order.

The finite certificate lists all prime powers \(Q\le187\), coprime to 3, with \(1<d(Q)\mid40\):
\[
(8,2),(16,4),(32,8),(5,2),(25,10),(11,5),(121,5),(17,8),(41,4),(61,5).
\]
No one has order 40. Such a bank must have a label contributing a factor 8, of cost at least 17, and a different label contributing a factor 5, of cost at least 11. The pair 17 and 11 attains the product. A single prime at this even target must be \(1\bmod80\); the loop below verifies the least such prime of projective order 40.

    from math import isqrt

    def prime(n):
        return n >= 2 and all(n % d for d in range(2,isqrt(n)+1))

    def period(Q):
        x = 1
        for j in range(1,41):
            x = 3*x % Q
            if x in (1,Q-1):
                return j
        return 0

    census = []
    for ell in range(2,188):
        if ell == 3 or not prime(ell):
            continue
        Q = ell
        while Q <= 187:
            d = period(Q)
            if d > 1 and 40 % d == 0:
                census.append((Q,d))
            Q *= ell
    assert sorted(census) == sorted([
        (8,2),(16,4),(32,8),(5,2),(25,10),(11,5),
        (121,5),(17,8),(41,4),(61,5)])
    assert next(q for q in range(81,14402,80)
                if prime(q) and period(q) == 40) == 14401

Archive transfers: [mixed cyclotomic-clock projection](https://github.com/eliottcassidy2000/abstract-structures/blob/bc106d1b96669dbc63175852d7812d054824936a/abstract-concepts/gilbreath-mixed-cyclotomic-clock-integral-projection.md) suggests asking whether cheap separate clocks beat a mixed one; [A203069 collar wheels](a203069-collar-wheel-two-site-coverage.md) suggest certifying a multiplicative bank by exhaustive small factors rather than only constructing one; the [Lonely Runner Zeckendorf bridge](../07-reflections/lrc-zeckendorf-bridge-s451.md) suggests distinguishing a chosen encoding from the invariant it reads. These are method analogies, not additional Tate hypotheses.
