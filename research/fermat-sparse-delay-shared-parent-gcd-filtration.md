# Shared-parent delay reads recover a sharp gcd filtration

The [consecutive-bank universality](https://github.com/eliottcassidy2000/math/blob/31d62dd7988d0e677eecab7981c283a6ec7fdf46/research/fermat-delay-consecutive-bank-integral-universality.md) applies to independent monomial registers. For a common parent one can do better, extending the [two-term analytic quotient](https://github.com/eliottcassidy2000/math/blob/15b427c9d92642c308381c5379ef2dda4bdf7a80/research/fermat-sparse-analytic-delay-bank-exact-root-quotient-and-smith-tariff.md) to arbitrarily many support terms under a separated-weight condition.

Let p be odd. After fixing the valuation of the parent and scaling the read, write it as
```
f(u)=u^d(1+Σ_i p^(β_i)c_i u^(h_i)),  u∈Z_p^×.
```
Assume p∤d and p∤h_i, all c_i are units, and the positive integer weights β_i are pairwise distinct. A named delay multiplies u by r∈1+pZ_p, r≠1, with a=v_p(r−1). Then the present read f(u) and one delayed read f(ru), both modulo p^K, recover on every compatible present fiber exactly the quotient of its residue branches by μ_g, where
```
g = gcd(p−1,d,{ h_i : β_i+a<K }).
```
The number of distinguishable branch classes is gcd(p−1,d)/g. An empty list makes them all tie. No number of extra integer delays along the same r-clock, forward or backward and at the same precision, refines this quotient, even adaptively.

**Proof.** Normalize the common present value first. Each observed branch is one unit residue class, with a unit derivative of f there; Hensel gives its unique lift to any admissible exact present value. Thus it is enough to treat f(u)=f(v) exactly: changing a lift by p^K cannot change any named unit-delay read mod p^K.

Write η for the Teichmüller lift of v/u mod p, so η^d=1. Let b be the first β_i for which η^(h_i)≠1. When none exists, f(ηu)=f(u) identically and uniqueness gives v=ηu, so every delay ties exactly. Otherwise f(ηu)−f(u) has valuation b, by the distinct weights. The unit derivative on that branch gives v_p(v−ηu)=b. For a term with η^(h_i)≠1, u^(d+h_i)−v^(d+h_i) is a unit; for one with η^(h_i)=1, the difference is divisible by p^b. The equal present read gives the exact subtraction
```
f(ru)−f(rv)
 =r^d Σ_i p^(β_i)c_i(r^(h_i)−1)(u^(d+h_i)−v^(d+h_i)).
```
LTE makes v_p(r^(h_i)−1)=a for all terms. The term of weight b is the unique lowest-valuation term, because every neutral term costs at least β_i+b+a>b+a. Thus the difference has valuation b+a exactly. For a nonzero integer delay j the same proof replaces a by a+v_p(j), including negative j (unit powers). Hence the one-step delay is optimal at fixed precision, and every pair invisible to it is invisible to every legal read. The displayed gcd is precisely the group of branch ratios not yet broken by any visible exponent.

At p=13 take d=12, terms (β,h)=(8,8),(9,9) and r=2^12. The branch census is 1 class through digit 9, then 3 classes at digit 10, then all 12 at digit 11. A Hensel replay on all twelve branches at each of twelve precisions checked the three steps. With a deeper resonance r=2^(12·13^A), every transition is delayed by A digits, not by 2A. In contrast the three independent monomial registers have consecutive-bank Smith exponents 0,A+1,2(A+1), because all exponent differences here are prime to 13. The improvement is from the shared-parent constraint, not from beating that independent-row lower bound.

The hypotheses matter: tied weights can cancel, or a p-divisible exponent difference can add its own resonance. This is a marked local analytic reconstruction, not a rational-lift or primality test.
