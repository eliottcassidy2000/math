# Cantor resonance: sharp second and fourth moments in arbitrarily short detuning windows

Combine the [ternary transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/6fea9d617f4faace8b90b97bd5cb40d20234b6f7/abstract-concepts/pell-cantor-detuning-ternary-transfer-strict-exponent.md), the [nearby resonance windows](nemenyi-pell-cantor-resonance-arbitrarily-short-detuning.md), and the [Frostman RMS bound](euler-erdos367-frostman-quantitative-detuned-banks.md). For the middle-thirds Cantor phase law and the marked transfer kernel with |P̂(n)| comparable to n^(−2), let E_K be the worst-phase error of the equally spaced K-arm bank. At M=3^J, uniformly for growing 1≪W≤M/8, one has
```
[ average_(1≤t≤W) E_(M−t)^p ]^(1/p)
       ≍ M^(−2) W^(−β_p),
β_2 = log_3(2)/2,      β_4 = log_3(8/3)/4.
```
In particular there is no W/M error term, even if W is a large fraction of M in the stated range. The ordinary averaging window K in [M/2,M] likewise has sharp second and fourth orders M^(−2−β_p), for arbitrary large M. The p=2 power cannot be improved as an RMS estimate for these windows, even though fixed quantiles can improve on it.

## Two exact moment transfers

Let w(x)=|cos(2πx)| and A_L(n)=∏_(j=1)^L w(n/3^j). For p=2 and p=4,
```
(1/3) ∑_(r=0)^2 w((x+r)/3)^p = c_p,
c_2=1/2, c_4=3/8.
```
Indeed the nonconstant frequencies of cos² are ±2, and those of cos⁴ are ±2,±4, none divisible by 3. Hence the mean A_L(n)^p over all residues modulo 3^L is c_p^L. Multiplication by any unit modulo 3^L preserves the mean. Factors of 3 in a frequency can be removed from the full infinite product exactly.

For the upper bound at the resonance, choose L=ceil(log_3 W)≤J. For each grid harmonic m, remove its 3-power to get m′. The first L factors for m′(M−t) have exactly the same magnitudes as those for m′t, since 3^J vanishes modulo every 3^j for j≤L. The W distinct t residues have average A_L(m′t)^p at most (3^L/W)c_p^L. This bounds the full-product moment, uniformly even for very large m. There is **no** need to truncate the harmonic sum at mW≈M. The Fourier grid identity, followed by Minkowski and ∑m^(−2)<∞, proves the upper bound. The same full-residue estimate with L=ceil(log_3 M) proves the ordinary-window upper bound.

## Matching lower bound on every macroscopic interval

For any sequence of intervals of integers I contained in [0,3^L] of length at least a fixed positive fraction of 3^L, the average of |λ̂(n)|^p is bounded below by a constant times c_p^L. To prove it, first choose a fixed-depth ternary cell wholly inside I/3^L, avoiding endpoints (the cell depth depends only on the length fraction). Write n=u 3^(L−d)+v in that cell. The low L−d factors give the weights A_(L−d)(v)^p. The other d factors and the infinite tail are a fixed continuous function of y=v/3^(L−d), nonnegative and with finitely many zeros: in λ̂(n) all tail factors after j=L+1 are uniformly separated from zero and their product converges uniformly to a positive function. There are only finitely many candidate cells.

Under the normalized weights on v, the last a sampled digits, i.e. the most significant a digits of v, have conditional probability at most (1/(3c_p))^a for any specified digit sequence, because each normalized transition is w^p/(3c_p). Averaging over the previous state gives the same bound. This base is strictly less than one for both p. Consequently small fixed neighborhoods of the finitely many zeros, each covered by at most two or three fixed-depth digit cells, have combined probability less than 1/2 uniformly in large L. On the complement the remaining factors have a uniform positive minimum. The mass in this one cell therefore proves the lower bound (the fixed number d of omitted digits only changes constants).

For the resonance lower bound take m=1. The first J factors of λ̂(M−t) equal those of λ̂(t) in magnitude, hence are at least |λ̂(t)|. The remaining tail at (M−t)/M∈[7/8,1] is bounded below: its sole possible zero in [0,1] is the first tail factor at 3/4. Apply the interval bound at scale W, and use E_K≥|P̂(K)λ̂(K)|. The ordinary-window lower bound is the same first harmonic applied directly on [M/2,M].

For example at resonance windows, the two sharp moments and Paley–Zygmund show that a fraction at least a constant times W^(−log_3(3/2)) of offsets have error at least a constant times the RMS scale. This is an averaging result on selected uniform banks, not the unrestricted Erdős #367 product bound.
