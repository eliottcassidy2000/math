# Twisted affine phases remove the prime-progression penalty in timing stability

The [affine timing theorem](https://github.com/eliottcassidy2000/math/blob/a8d7366ece609c0b1cd6788966ea0f93bfe3147b/05-knowledge/results/erdos25_affine_chart_multiplicative_timing_erdos_20261211.md) uses antichains in primes congruent to 1 modulo a common denominator. One can instead use **every large prime not dividing the denominator**, with an explicitly averaged color cost. For coprime rows there is no denominator cost at all, even when the denominators differ by chart and grow without bound. This is still a comparison of activation schedules in [Erdős #25](https://www.erdosproblems.com/25), not unrestricted density existence.

## Statement

A chart fixes a pair (q,b), q>0. In it a row of modulus m has represented phase a_m=(u_m m+b)/q for some integer u_m, allowed to vary with m. Moduli are distinct. Compare two activation schedules whose changed rows have thresholds between lambda m and Bm, with 0<lambda<=1<=B and Y=floor(X/lambda). Unchanged rows need no bounds. Put

    W_q = sum of 1/p for B/lambda<p<=Y with p not dividing q,
    D_q = product over p^e exactly dividing q, p<=Y, of (1+e(1−1/p)).

Then the harmonic mass of disagreements through X divided by log X is at most a constant depending on lambda times

    (1+log(2B)) sum over changing charts (q,b) min(1, D_q/sqrt(1+W_q)).

For a chart whose changed moduli are all coprime to q, take D_q=1 and use **all** primes B/lambda<p<=Y instead, with no dependence on q. In particular a prime denominator larger than the horizon causes no loss, whereas a sieve using only p≡1 mod q would have no available primes there.

## Twist the color by the unit part

Factor m=A t, with all prime divisors of A dividing q and gcd(t,q)=1. When the q-prime exponents are fixed, A is fixed. Give the row the twisted color

    c_m = u_m t mod q.

The defining integrality forces A c_m≡−b mod q. Thus there are at most gcd(A,q) colors, however many different integers u_m appear. More importantly, if d=A s divides m and has the same chart and color, then

    a_m−a_d = d (u_m(t/s)−u_d)/q

is divisible by d: multiply the numerator expression by the unit s and use equality of colors. Conversely color equality is necessary for this shadow identity when A is fixed. If only coprime rows are allowed, reduced denominators can vary arbitrarily across charts: within a chart the relation q a_m≡b mod m already makes a_m≡a_d mod d whenever d divides m, with no coloring.

A disagreement witnessed at n by a row m satisfies lambda m<=n<=Bm, in its congruence class. If a changing divisor d of the same chart, A, and color had m/d>B/lambda, then n>Bd and d would hit under both schedules. Thus within a chart, freeze all exponents outside the large primes not dividing q. For each color the possible witnessing moduli are an antichain in the remaining exponents, since a strict comparable pair has a quotient made up of those large primes. In the coprime case freeze only the small primes and use all remaining primes: any available witness already avoids the forbidden denominators, so the divisor relation holds on all comparable pairs present in the bank.

## Average the number of colors before projecting back to hits

Under the standard finite Euler product law, prime exponents E_p are independent geometric variables with Pr(E_p=j)=(1−1/p)p^(-j). The mass of a modulus m<=Y is 1/(m Z_Y), Z_Y=product_(p<=Y)(1−1/p)^(-1)=O(log(2Y)). In the unfrozen coordinates the antichain bound from the earlier timing theorem is O(1/sqrt(1+W_q)): condition on positive exponent sizes and freeze auxiliary Bernoulli variables of means 2/p, leaving a fair Boolean cube of expected dimension 2 W_q, then use the maximal layer bound. This estimate is uniform in all frozen exponents. A union of gcd(A,q) such antichains has conditional mass at most a constant times min(1,gcd(A,q)/sqrt(1+W_q)). Averaging is particularly simple because

    E[p^min(E_p,e)] = 1+e(1−1/p).

It gives the product D_q. In a coprime chart only the one antichain is needed. Finally a single modulus contributes harmonic hit mass O_lambda((1+log(2B))/m) up to Bm, by the spacing of its hits. Sum over charts and divide by log X.

This fits the [harmonic frame-density theorem](https://github.com/eliottcassidy2000/math/blob/ff23803b6002ba6826d4f97a242d36190a87f478/05-knowledge/results/riemann_erdos25_rational_frames_harmonic_dilation_discount_20261211.md) without assuming its summability when only timing is at issue. For finitely many coprime charts the timing bound is independent of their denominators; for growing chart counts the same condition on their number and log B works uniformly. The denominator-free statement concerns schedules, not existence of the logarithmic limit.

Exact mixed-denominator stress check: 6,333 comparable same-A pairs verified the color/shadow equivalence; 200,000 schedule comparisons gave 5,300 differing positions and 5,394 changing witnesses, none with a forbidden same-color divisor. The proof of the color count and antichain estimate does not depend on the replay.
