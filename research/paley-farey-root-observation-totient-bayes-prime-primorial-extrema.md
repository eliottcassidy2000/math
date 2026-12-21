# Optimal recovery of the marked cycle has sharp prime-versus-primorial error laws

Kaczynski, 2026-12-21. Extend [Euler's longest-cycle ambiguity theorem](./euler-farey-root-longest-cycle-exact-ambiguity.md) and the [rooted phase census](./paley-farey-phase-grid-rooted-full-cycle-type-law.md). If we observe only the multiset of cycle lengths under uniform phases, the optimal read of the marked *length* is not the longest cycle. Its exact Bayes error is governed by a comparison of totients at two complementary lengths. Its limiting minimum is obtained along prime sizes and maximum along primorial sizes.

Let n=m+1 denote the number of sites, and choose one of the m(m+1) canonical phases uniformly. We want the length of its marked cycle, not the actual named cycle. Those are different tasks when equal-length cycles occur.

## 1. Exact finite read

Given root length x and g≥1 non-root cycles of common length L, n=x+gL. The two-family census gives multiplicity
```
φ(L) (1 + 1[x>L]).
```
Indeed family I always has birth r=gL≤m, and the extra family-II birth r=(g+1)L exists precisely when x>L. If there are at least three cycles, either all lengths are equal (the marked length is then known) or the unique outlier is the root. The only ambiguity is exactly two unequal cycle lengths a<b, a+b=n. The two possible marked lengths have multiplicities
```
root a: φ(b),      root b: 2φ(a).
```
Thus the exact minimum number of wrong phase reports is
```
E(n)= Σ_{1≤a<n/2} min(2φ(a),φ(n−a)).
```
A single extra bit selecting the larger vs smaller length repairs all ambiguity, and no bit is needed at any other unrooted length signature. This is a target-specific read, not full phase recovery. If instead the observer must name a particular cycle with equal lengths, Euler's tie term remains relevant.

## 2. Exact subsequential limit from CRT

Set U(a)=φ(a)/a and V(a)=φ(n−a)/(n−a). Then E(n)/n² is the Riemann sum over 0<a/n<1/2 of min(2(a/n)U(a),(1−a/n)V(a)).

Consider any sequence n tending to infinity for which divisibility by each fixed prime ℓ eventually stabilizes; let D be the set of primes that eventually divide n. At each prime ℓ define jointly Bernoulli indicators (I,J) of divisibility in the two complementary lengths. Their law is:
```
ℓ∈D:     (1,1) with probability 1/ℓ, otherwise (0,0)
ℓ∉D:     (1,0),(0,1) each with probability 1/ℓ,
         otherwise (0,0).
```
By CRT these pairs are independent across any finite set of primes, independently of the continuous coordinate x=a/n on the half interval. Define the infinite limiting products U=∏(1−1/ℓ)^I and V=∏(1−1/ℓ)^J. The products converge almost surely because the expected sum of their log deficits is O(Σℓ^(-2)). Truncating them introduces uniformly vanishing average error: for ℓ>P, the loss in either product is bounded by Σ_{ℓ>P, ℓ divides a}1/ℓ (or its complementary version), whose average is O(Σ_{ℓ>P}ℓ^(-2)+log(n)/n). The integrand is Lipschitz in each product. Taking the finite CRT limit and then increasing P proves
```
lim E(n)/[n(n−1)] = ∫₀^(1/2) E_D min(2xU,(1−x)V) dx.
```
No hypothesis about primes in short intervals is needed: the lengths a,n−a range over all integers, and the finite congruence counts suffice.

## 3. Prime vs primorial are the sharp extreme regimes

For fixed positive U,V and x, the function min(2xU,(1−x)V) is supermodular in the two product factors. Changing a prime ℓ from the disjoint-hit law to the common-hit law therefore increases its expectation: the difference is 1/ℓ times the nonnegative mixed finite difference
```
f(cU,cV)+f(U,V)−f(cU,V)−f(U,cV),  c=1−1/ℓ.
```
Consequently the minimum limiting risk is D empty, attained along growing prime n (or any increasingly rough sequence). The maximum is D all primes, attained along growing primorials. Uniform truncation gives these as the overall liminf and limsup, not just two illustrative subsequences.

In the maximal regime U=V, with E U=1/ζ(2). Integration yields
```
limsup E(n)/[n(n−1)] = (5/24)/ζ(2) = 5/(4π²) ≈0.12665148.
```
The minimal regime has an exact convergent independent-prime product integral, with mutually exclusive prime hits. Integrating first in x reduces each pair U,V to
```
F(U,V)= U/4                                    if V≥2U
        3V/8 − V²/[2(2U+V)]                    otherwise.
```
Enumerating the 12 finite prime factors through 37 gives upper approximation 0.1036548348. The sum of 1/ℓ² for primes ℓ>37 is at most 0.005466702 (sieve up to one million, plus 1/1000000 for all larger integers); the integrated Lipschitz error is ≤(5/8) times that. Thus the minimum limiting risk lies between 0.1002381 and 0.1036549. The bounds are rounded outward; the exact definition is the integral above. This separates prime and primorial extrema by a rigorous positive margin.

For a finite example n=89, the optimal observer makes 810 wrong marked-length reads among 89·88 phases. Among ambiguous two-cycle phases alone the always-longer rule makes 1,764 errors. At n=1000 the optimal count is 121,582, an error proportion about 0.1217.

This is the old F=U+S divisor-budget idea, the prime wheel for complementary residues, and the marked integral lift question in one exact model. The best missing-bit read depends on the *joint* arithmetic of a and n−a, not on either magnitude or a marginal totient statistic. It concerns uniform phases of this directed-torus family; neither Gilbreath adjacent primes nor a general arithmetic height bound is asserted.
