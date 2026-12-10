# A p-adic Fermat probe collision remembers the parity of the separation

**Status: PROVED** for Haar measure on Z_p. This is a local square test, not an integer factorization result.

The [mod-p Fermat two-probe count](fermat_gap_pollock_elliptic_correlation_weil_20261210.md) has an exceptional overlap at h=2a for a²=2. The [mixed Pollock collision primes](https://github.com/eliottcassidy2000/math/commit/dba9f2dae70680631d4629e6e1017bb434bf05a6) suggest asking what survives if the overlapping roots separate by a high power of p. Here the answer distinguishes odd and even separation orders.

Let p≡1 mod 8 be prime, a∈Z_p with a²=2, and let L(h) be the Haar probability that both x²−2 and (x+h)²−2 are squares in Z_p. Include zero (measure zero in this setting). At h₀=2a,
~~~
L(h₀) = (p−9)/(4p) + 3/[2(p+1)].
~~~
For h=h₀+δ with finite D=v_pδ≥1, put d=δ/p^D and ε=χ_p(2ad). The loss is
~~~
L(h₀)−L(h) = p^(−D) ×
    1/[2(p+1)]                         if D is odd,
    (p²+1)/(4p(p+1))                   if D is even and ε=−1,
    (p²+4p+1)/(4p(p+1))                if D is even and ε=+1.
~~~
Thus the order of approach to exact contact can be p^(−D−1) on odd shells but p^(−D) on even shells; the leading unit matters only on even shells.

## Proof

Among residue classes mod p all nonroot classes are unchanged by δ. In the class x≡a, the other factor is a unit congruent to 16, and at the shifted root class x≡−3a the unshifted factor is likewise a unit congruent to 16. Each single-root test has the same Haar mass before and after perturbation (translate the moving root). At h₀ the three accepted root classes are a, −3a and −a. Their conditional acceptance is p/[2(p+1)], the probability of an even residual valuation and one fixed unit character. The other (p+3)/4−3 accepted classes pass everywhere. This gives L(h₀).

In the common class write x=−a+t. The two factors are t(t−2a) and (t+δ)(t+δ+2a). As p≡1 mod 4, the two accompanying units have the same fixed quadratic character κ=χ_p(2a). For v_p(t)<D, both tests read the same valuation and unit as at exact contact. It remains to compare the ball t=p^D w, of mass p^(−D).

If D is odd, success now needs both w and w+d to have positive, odd valuation, impossible because d is a unit. Exact contact passes with probability 1/[2(p+1)] in that ball. If D is even, off w≡0,−d mod p we need χ(w)=χ(w+d)=κ. The standard quadratic sum gives (p−3−2ε)/4 such residues: each single sum over the permitted residues equals −χ(d), and the product sum is −1. The two exceptional root residues contribute together 1/[p(p+1)] precisely when ε=+1, by the conditional square probability 1/[2(p+1)] on a p-divisible argument. Subtract this combined probability from the exact-contact probability p/[2(p+1)] in the ball. This yields the stated losses.

## Finite replay

At p=17 take a=39927 modulo 17^4 (so a²=2 there). Enumerating square residues and x mod 17^4 gives losses approximately 0.0016403 for D=1,d=1, and 0.0008261 or 0.0010057 for D=2 with d=1 or d=3. The Haar predictions are respectively 0.0016340, 0.0008198, and 0.0010121. Every disagreement between a finite-depth test and Haar acceptance lies in a simple-root class mod 17^4 of at least one factor, so the error in a difference is at most 8/17^4. In particular finite-depth equality should not be assumed.

Next test: if several common-root pairs split at separately prescribed valuations, can the loss be added across disjoint p-adic residue charts, and what happens when three probes share one chart? The exact split here depends on the square class of the simple-root derivative and on both unit tests, not on just the mod-p overlap.

## The first finite-depth discrepancy reads the separation exactly

Let L_K(h) be the fraction of x mod p^K for which both probes are squares mod p^K, allowing the zero residue. Define s_K=p/[2(p+1)] if K is even and s_K=1/[2(p+1)] if K is odd. For K≤D, L_K(h)=L_K(h₀) simply because the shifts are congruent. For K>D put I=1 if D is even and ε=1, and I=0 otherwise. Then
~~~
L_K(h₀)−L_K(h) =
  L(h₀)−L(h) + (1−2I)p^(−K)(1−s_K).
~~~
Indeed, the only differences from the Haar tests arise in unresolved root balls, where the corresponding factor vanishes mod p^K. At the exact collision there are three unresolved accepted balls. In the perturbed case with K>D, the two unshared balls remain accepted, and the two former shared roots now give two different unresolved balls, each accepted at finite depth precisely when the *other* factor has even order D and correct unit character. Within any such ball, replacing the finite-depth automatic pass by the actual local test retains the fraction s_K; at the exact collision the two local tests agree. Subtract the two corrections.

In particular the first difference is at K=D+1. Measured in numbers of residues mod p^(D+1), it is exactly
~~~
1          for odd D,
(p+3)/4    for even D with ε=−1,
(p−1)/4    for even D with ε=+1.
~~~
This is an exact depth-and-leading-unit observer for a known collision chart, not a claim that arbitrary unmarked p-adic statistics reconstruct the roots. The [first-conductor versus stationary-tail distinction in the mixed-cube discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796902457394149) motivates keeping these finite and limiting counts separate.
