# Two-ended return barriers give a 3/2 logarithmic saving in Collatz occupancy

2026-12-16. For either signed shortcut map T on positive integers, let S be forward invariant and let T be injective on S. Uniformly over S and over **every translated height interval I of length X**, 
```
#(S intersect I) <= C X^theta / log(2X)^(3/2),
alpha = log_3(2),  theta = H_2(alpha) = 0.949955527... .
```
This is a range bound for one nonrepeating orbit (or an individual primitive cycle), not a density bound on divergent seeds and not a proof of Collatz. It sharpens [the fixed-time translated recursion](https://github.com/eliottcassidy2000/math/blob/f424d5cdf976e4ae06a9d949f4a7812c0aaeab7d/research/collatz-recursive-occupancy-entropy-threshold.md). It also answers the [variable-time collision issue in the first-crossing calculation](https://github.com/eliottcassidy2000/math/blob/0872c84b679ab2d631a4c0ca3d7961eb99b130d0/research/collatz-individual-orbit-power-sparsity-from-parity-survival.md): we do not assume a first-hit map is injective across times.

## Pay for the variable return time by narrowing the target

Put k=floor(log_2 X) and let H_r=o_r-alpha r be centered odd counts of the first r shortcut steps. Fix constants c>0 with c theta log(3)>1, and choose a large fixed D later. Call a word low if at some time 1<=r<=k it satisfies
```
H_r <= -D - c log(1+min(r,k-r)).
```
Assign it any one such time. At each exact r and exact odd count o the possible endpoints from I fit in a single translated interval of length
```
X 3^(o-alpha r) + O(X^gamma),  gamma=log_2(3/2)<1.
```
Indeed the affine slope depends only on r,o and all additive carries have magnitude O((3/2)^r); signs do not affect this bound. T^r is injective on S, so that cohort is bounded by the uniform interval capacity at the shorter length. This operation is separate for each r; no cross-time injectivity is used.

Write j>=0 for the integer distance of o below the largest allowed low count at r. The length is bounded by X a_(r,j)+C X^gamma with
```
a_(r,j) = 3^(-D-j) (1+min(r,k-r))^(-c log 3).
```
Choose gamma<eta<1 and induct on integer X with comparison function Phi(X)=X^theta/log(2X)^(3/2). The O(k²) cohorts with X a_(r,j)<=X^eta contribute o(Phi(X)) times the inductive constant, by the bound at a length O(X^eta). In the other cohorts the endpoint-length bound is at most 2X a_(r,j) at sufficiently large X (enlarge the cutoff to account for rounding). Their total divided by Phi(X) is bounded by the induction constant times C_eta sum_(r,j) a_(r,j)^theta. There are at most two r with each value of min(r,k-r), so the sum is O(3^(-D theta)), uniformly in k. Fix D to absorb this into the induction. All lengths here are genuinely smaller than X.

## High words see a barrier from each end

Use independent Bernoulli(alpha) letters as a **counting measure on words**, not as an assumption on any orbit. A word with terminal excess h=H_k has probability 2^(-theta k) exp(lambda h), where lambda=log(alpha/(1-alpha))>0. Take a first and last block of floor(k/3) letters, with an independent middle block. A high word has h>-D. Its first block stays above -D-c log(1+j) at each prefix j. Its reversed last block has cumulative excess H_k-H_(k-j) bounded above by h+D+c log(1+j). The two constraints depend on disjoint blocks once h is fixed. The centered walk estimate below bounds their probabilities by O(1/sqrt(k)) and O((1+h+D)/sqrt(k)), respectively. Conditional on both blocks, prescribing exact h fixes the middle block's odd count; its mass is at most O(1/sqrt(k)) by the binomial bound. Thus the high probability at exact h is O((1+h+D)/k^(3/2)). Convert it to word count using exp(-lambda h) and sum over the unit-spaced h>-D. The result is O(2^(theta k)/k^(3/2)). Every length-k Collatz parity word allows one residue mod 2^k, hence at most two representatives in an interval of length X. The high contribution is O(Phi(X)), closing the induction after bounded X is absorbed in its constant.

## Elementary moving-wall estimate used above

For a centered Bernoulli increment (or its negative) and its partial sums R_n, put b_n=A+c log(1+n), A>=0, tau=min{n>=1:R_n>b_n}, and Q_n=P(tau>n). Let U_n=E[(b_n-R_n)1_(tau>n)]. Centered increments and bounded overshoot give
```
U_n <= A+C + sum_(j=1)^n (b_j-b_(j-1)) Q_(j-1).
```
This follows by writing the expectation one step before killing and summing the overshoot at the first exit, which is bounded by one. Let V_n=1+A+C+sum_(j<=n) (c/j) Q_(j-1), so V_n is nondecreasing. On survival with terminal gap at least epsilon sqrt(n), its probability is at most U_n/(epsilon sqrt(n)). On survival with smaller gap, first survive to floor(n/2), then ask the independent remaining increments to end in an interval of length epsilon sqrt(n). Their binomial point-mass bound gives a conditional probability at most C'epsilon+O(n^(-1/2)). Choose epsilon small then n large so that this is at most 1/4. Altogether
```
Q_n <= C_epsilon V_n/sqrt(n) + (1/4) Q_floor(n/2).
```
Induction, using monotonicity of V and the coefficient (1/4)sqrt(2)<1, gives Q_n<=K V_n/sqrt(n+1) for all n. Now V_n-V_(n-1)<=K c n^(-3/2) V_(n-1), whose product converges, giving Q_n=O((1+A)/sqrt(n+1)) uniformly in A. This is the needed logarithmic-wall specialization; compare [Denisov–Sakhanenko–Wachtel on general moving boundaries](https://arxiv.org/abs/1801.04136).

## Consequences and scope

Every such set S now has sum_(x in S) x^(-theta) finite by dyadic summation, with no additional logarithmic factor. For a nonrepeating orbit, the [signed table comparison](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md) also makes the corresponding bare multiplier sum at exponent theta converge. At density-one times the multiplier exceeds j^(1/theta) (log j)^q for every q<3/(2theta). The variable-time idea is the same accounting distinction as the [named grid footprint veto](https://github.com/eliottcassidy2000/math/blob/37ecc51c387ead97b53d80b3305dde76eb54d5ed/research/moore57-double-c8-disjoint-contact-loss-and-moving-footprints.md): one can charge separate named cohorts without pretending their targets are disjoint, provided their total capacity is summable. The argument still permits a sufficiently sparse orbit escaping to infinity.
