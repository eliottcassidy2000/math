# The least ramification that repairs a correlated clock's unit target

This continues [the correction at the principal-unit boundary](https://github.com/eliottcassidy2000/math/commit/e986efe446efe430fdc8f5d08b28fb469c72618b) and compares with [the corresponding rank obstruction](https://github.com/eliottcassidy2000/math/commit/9f257b937b87c9c5f2c742ea51b0962d8306800a). The question is which *local coefficient field* permits a rank-one unit character, not whether a global shtuka exists.

Let p be odd. Let a closed correlated deck D have a continuous surjection w:D→Z_p with dense torsion in its kernel, and distinguished transport δ with w(δ)=p^s. Fix a nontrivial u∈1+pZ_p and β=v_p(log u), which is at least 1. Seek a continuous character χ:D→1+𝔪_K with χ(δ)=u, for a finite extension K/Q_p. It is important not to assume that χ kills the kernel: K may contain p-power roots of unity.

**Theorem.** For s<β the coefficient field Q_p suffices. For s≥β, put r=s−β+1. The least possible ramification index of K is exactly p^r. It is attained by the totally ramified degree-p^r field of a single explicit Eisenstein root; even allowing kernel torsion characters cannot lower the index. Every minimally ramified solution contains a root field of that type. In particular the first missing unit, at s=β, costs exact degree and ramification p.

## Construct the unit return

If s<β, exp(log u/p^s) is a principal unit over Q_p and its continuous w-th powers give χ. If s≥β, write u=u₀^(p^(β−1)) with u₀=exp(log u/p^(β−1)) and v_p(u₀−1)=1. The polynomial
```
f(Y)=(1+Y)^(p^r)−u₀
```
is Eisenstein: all nonleading binomial coefficients are p-divisible and the constant term has valuation one. Let a=1+Y in its root field, so a^(p^r)=u₀ and a^(p^s)=u. Then χ(x)=a^w(x) is continuous. These powers use integer powers and the limit in the principal unit group, not the exponential series at the too-shallow logarithm. In a finite extension a^(p^n)→1, so the powers extend from Z to Z_p.

The different exponent, in the valuation normalized at the root uniformizer, is r p^r: the root generates the integers in its Eisenstein field, and f'(Y)=p^r times a unit. Thus the discriminant exponent over Q_p is also r p^r. At p=3, u=−2 and s=1, the missing cube root is supplied by Y³+3Y²+3Y+3, of discriminant −108.

## Necessity even with torsion in the target

The log of any χ kills dense torsion and hence the entire kernel of w. It factors as w multiplied by log(u)/p^s, since w(δ)=p^s. Choose a lift x of 1 and set a=χ(x); then log(a^(p^r)/u₀)=0. The logarithm's kernel on principal units in a finite p-adic field consists of p-power roots of unity: a sufficiently high p-power enters the domain where log and exp are inverse. Thus
```
a^(p^r)=u₀ ξ
```
for a p-power root of unity ξ in K. If ξ=1, the Eisenstein polynomial already forces ramification divisible by p^r. If ξ has order p^j>1, then v_p(ξ−1)=1/[p^(j−1)(p−1)]<1, so the same valuation holds for u₀ξ−1. For a principal unit b with v_p(b−1)<1/(p−1), the binomial formula gives v_p(b^p−1)=p v_p(b−1). At or above that threshold the next valuation is at least p/(p−1)>1. Since the final valuation here is smaller than 1, all the intermediate steps must be below the threshold. Hence
```
v_p(a−1) = 1/[p^r p^(j−1)(p−1)].
```
The ramification index is divisible by that full denominator, strictly greater than p^r. This rules out all torsion shortcuts, and shows why any minimal index forces ξ=1. The standard root-of-unity valuation used here follows by applying Eisenstein to Φ_(p^j)(1+Y); its degree is p^(j−1)(p−1).

## Separate what has changed

Passing to K repairs the unit target but neither changes the deck nor adds information to incomplete threshold read sets. With β=v_p(log u), the exponent p^r agrees with the minimum rank of a base-field linear realization in the setting where the determinant forces the rank divisibility. Restriction of scalars on the explicit ramified field gives that rank. This is an invertible unit-arm result only; it says nothing about the noninvertible comparison or about global descent across primes.
