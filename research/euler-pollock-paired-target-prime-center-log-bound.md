# A prime-center second moment gives an explicit logarithmic Pollock pair count

The [shared-index pair bound](gauss-pollock-shared-five-indices-global-pair-count.md) counts paired tetrahedral and octahedral totals from the same quartet and singleton. Its lower bound X^(4/3−ε) can be sharpened to

    number of paired targets ≤ X in each coordinate  ≫ X^(4/3)/(log X)^(3/2).

Here the restriction to prime centers is used only to control pair collisions. Take primes a in [A,2A], singleton indices s in [9a,10a], and positive Eisenstein norms Q/4≤a²/16. The same small-norm argument as in the linked proof ensures distinct nonzero terms in both solid laws. The prime number theorem and the Bernays norm count used there give ≫ A⁴/(log A)^(3/2) marked triples (a,s,Q). Both targets are O(A³).

For a paired value (T,O), define h=O−4T=8a+s. The data (a,h,T) determine s and Q, so at fixed a the mapping is injective. For distinct prime centers a,b in the interval, count the collisions between those centers. There are O(A) possible h. Once h is fixed, any realizing norm Q at a must satisfy
```
b | 6T−h³+h
  = 56a³−8a+6aQ+(h−8a)³−(h−8a)−h³+h.
```
The Q coefficient is 6a, a unit mod b for large A. Thus at most one class of Q mod b can collide. The permitted Q range has length O(A²) and b≥A, so there are O(A) candidates, even before checking Q is a norm. Once a,h,Q are given, a putative b-packet is unique as a marked triple. This bounds total collisions by O(A²(A/log A)²)=O(A⁴/(log A)²), smaller than the marked count by a factor O(1/√log A). Subtract the number of collision pairs from the marked count: each multiplicity-m fiber loses m−1≤binom(m,2).

Take A a sufficiently small constant times X^(1/3). This is an explicit global pair count in one chart, not a density or coverage theorem for either target alone. It is a named-center analogue of separating true overlap from mere matching marginal counts: the second mark h reduces a potential collision to one norm residue in its rival center.
