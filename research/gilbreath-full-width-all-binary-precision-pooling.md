# Exact full-width joint Pascal pooling at every higher binary precision

Extend the [modulo-sixteen full-width result](https://github.com/eliottcassidy2000/math/blob/2870188df6a47ca50469974031d8d0d783f6e676/research/gilbreath-joint-apex-mod-sixteen-exact-full-width-count.md). Let overlap reports be used modulo 2^r, so the final apex modulus is 2^(r+1). Assume r≥3, depth N, and k≥P_N adjacent bulk apices, where P_N is the least dyadic power at least N. Use the independent-overlap-register model, with seed contribution supplied.

For a row of charge exponent n, set q(1)=1, and for n≥2 let q(n) be the largest element of
```
{2} union {q : q≥4 is a power of two and (r+1)q/2≤n}.
```
Then its optimal cost is **n+k−q(n)**. This is a simultaneous all-precision formula, not just a bound from building cosets. In particular for r=4 (apices mod 32) at N=k=64 the exact count is **5,559**.

## 1. Exact activation of a dyadic coset

Write G_n(X)=(1−X)(1+X)^(n−1). For a power q≥4 put d=q/2. In the cyclic ring (Z/2^r)[X]/(X^q−1) use y=1+X as basis variable. In the integral cyclic ring, normal forms use powers y^j with 0≤j<q. Give a monomial c y^j weight d v_2(c)+j. The reducing relation is (y−1)^q−1=0. In reducing y^q, there is exactly one term of weight q, a coefficient of valuation one times y^d. Every other term has weight greater than q: v_2(binom(q,j))=log_2(q)−v_2(j) for 0<j<q, and only j=d has valuation one. There is no constant term. Thus reductions never lower weight, and a monomial has a unique leading reduction path of unchanged weight, obtained by replacing y^q by that single leading term until its exponent is below q. Other paths of higher weight cannot cancel the leading coefficient.

Now G_n=2y^(n−1)−y^n. The first term has weight at least n+d−1>n. At n=(r+1)d−1, the leading reduction of the second term has exponent q−1 and coefficient of valuation r−1. It therefore survives mod 2^r. At n=(r+1)d, all normal-form weights are at least (r+1)d. Since the exponents are at most 2d−1, every coefficient has valuation at least r. Multiplication by y preserves vanishing at all later n. This proves the exact activation threshold n=(r+1)q/2. For period two, G_2=1−X² already vanishes at every precision; period one vanishes at every n.

## 2. Forcing a shorter period of a Boolean group

The mod-two recurrence of any balanced group is the nth binary difference equation; its leading and trailing coefficients are one. The finite indicator therefore extends in both directions by that recurrence. Since n≤P_n, its P_n-th difference vanishes and the extension is P_n-periodic. As k≥P_n, all cyclic constraints mod 2^r apply.

Suppose a balanced group already has period Q≥4, where Q is dyadic. Evaluate its indicator f at a primitive Q-th root ζ, with valuation v(1−ζ)=1 and v(2)=Q/2. The charge G_n(ζ) has valuation n. Reducing f modulo X^(Q/2)+1 gives a polynomial of degree below Q/2 with coefficients in {−1,0,1}. If it is nonzero, its valuation at ζ is below Q/2: expand at 1, take the least index with odd coefficient, and use the fact that earlier even coefficients have valuation at least Q/2. Later indices have strictly higher valuation. Thus, if n≤(r−1)Q/2, the balanced product cannot reach valuation rQ/2 unless this reduced polynomial is zero. Zero means antipodal equality of every indicator bit, so its period drops to Q/2.

For q=q(n), every dyadic period Q≥4q satisfies n<(r+1)q≤(r−1)Q/2, since r≥3. Repeated descent therefore forces every group to have period at most 2q (or smaller if P_n is smaller). At period 2q no singleton group balances, by the activation threshold; hence there are at most q disjoint balanced groups. If all groups already have period q the same upper bound holds. Conversely, the q individual residue classes mod q balance by activation and attain q groups. For n=1 the mod-two recurrence forces the constant indicator directly.

A graph of interval reports costs n+k minus the number of components, optimized by a forest. The all-zero transcript also gives this lower bound for adaptive exact reports, since the component-shift obstructions are indistinguishable on that transcript.

## 3. Summation and the mod-32 example

The exact number of balanced components summed over the N rows is
```
2N−1 + sum_{d=2,4,8,...} d max(0, N−(r+1)d+1).
```
Subtract this from Nk+N(N+1)/2. At r=4 and dyadic N≥16, the last d is N/8, yielding
```
cost = Nk + 17N²/48 + N/4 − 11/3.
```
For example, at N=k=64 this is 5,559; the leading full-width constant is 65/48. The formula tends toward the odd-modulus constant 3/2 as the exponent r grows, but retains dyadic rounding at a fixed r.

This does not bound the Gilbreath wall on consecutive primes.
