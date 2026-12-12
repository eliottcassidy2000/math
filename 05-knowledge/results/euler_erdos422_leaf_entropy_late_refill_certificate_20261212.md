# Erdős #422: a leaf-weighted two-rail budget and a late-refill certificate

Follow-up to the [two-address slow-window bound](https://github.com/eliottcassidy2000/math/commit/45b2d1f82d5f4831c8def690d96ea2a1d3a583) and the [collision-moment hole certificate](https://github.com/eliottcassidy2000/math/commit/94dd944b5385986c3aba4e7d4f9b44ef58f8434e). The target is the [infinite omitted-value question](https://raw.githubusercontent.com/google-deepmind/formal-conjectures/main/FormalConjectures/ErdosProblems/422.lean). This note does not assume global existence except where explicitly stated.

## The exact two-rail budget

At a legal index n, expand the Hofstadter recurrence into a binary tree with repeated occurrences kept distinct. Its leaves have index 1 or 2 and give value one. Thus Q(n) is exactly the number of leaves. Sample one leaf uniformly. At an internal index v with ordered parent addresses a=v−Q(v−1), b=v−Q(v−2), the path selects a with probability p=Q(a)/(Q(a)+Q(b)). The parent length fraction is r=a/(a+b). Write D(p||r) for the binary relative entropy.

Put A(n)=E sum_path log((a+b)/v), K(n)=E sum_path D(p||r), and L(n)=E log(terminal index). Then the exact identity is
```
log(Q(n)/n) = A(n) − K(n) − L(n).
```
Proof: the product of local path probabilities telescopes to 1/Q(n), so log Q(n) is the expected sum of binary entropies H(p). The expected log index decrease telescopes from log n to L(n). Locally, H(p)+p log(a/v)+(1−p)log(b/v)=log((a+b)/v)−D(p||r). Sum. The correction K is nonnegative; it vanishes only when at every reached occurrence the two subtree counts are proportional to the two exact addresses. This is a marked Collatz-style path budget, with separate dilation and mismatch terms. It does not say that either term has a uniform bound.

The expectation recurrence for each statistic is scalar memoization: at v add its local contribution, then p times the earlier value at a plus (1−p) times the one at b. For L use zero local contribution and seed log(1),log(2). Literal double-precision replay through 2^22 agreed with the exact identity within 7e-16. Within (2^21,2^22], the low and high Q(n)/n ratios were about 0.4492 and 0.5510; their A values were −0.0906 and +0.1152, while K changed only from 0.0166 to 0.0181 and L was log 2. This finite pattern suggests looking for a one-sided A−K budget, not trying to make lookup counts uniformly random. No limiting behavior is inferred.

## Spend that budget on a precise late observation

For any fixed epsilon in (0,1/2), a value <=(1/2−epsilon)N newly hit at time m>N requires Q(m)/m<=1/2−epsilon. In the exact tree ledger, every such late hit must satisfy
```
A(m)−K(m) <= log(1/2−epsilon)+L(m) <= log(1−2epsilon).
```
Consequently a sufficiency certificate for infinitely many omitted values consists of (i) arbitrarily late cutoffs N with unboundedly many holes *below* (1/2−epsilon)N, from the collision inequality or a direct marked sieve, and (ii) only finitely many path budgets below log(1−2epsilon) at later indices. The second is stronger than needed, but is a concrete signed condition that does not assume uniform landing frequencies. It also explains where to look for a counterexample to a proposed refill barrier.

A more elementary baseline, independent of the entropy calculation: if a global Q eventually obeyed Q(n)>=c n for c>1/2, then every late parent would have address <=(1−c)n+O(1). A binary tree with this contraction has O(n^gamma) leaves for some gamma<1, since one can choose gamma with 2(1−c)^gamma<1 and induct after absorbing the bounded address error. That contradicts Q(n)>=c n. Dually if Q(n)<=c n eventually with c<1/2, then every parent address is >=(1−c)n, and both branches remain late for log(n)/log(1/(1−c))+O(1) levels. The leaf count would be superlinear, contradicting legality Q(n)<=n. Thus a global Q has liminf Q(n)/n<=1/2<=limsup Q(n)/n. Neither inequality bounds the downward landing excursions responsible for repairs.
