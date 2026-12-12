# Physical subcube queries fail the perfect two-lie sphere at 78 phase bits

For the [physical reflected-bank family](hadamard_crt_independent_phase_noisy_subcube_banks_20261212.md), one lie meets the sphere bound. With two lies, r=78 has binary sphere lower bound **90**, but no sequence of actual subcube probes can attain it: at least 91 are necessary. This is a restriction of the physical query type, not an upper bound or a failure certificate for arbitrary yes/no questions.

The sphere equality is numerical:
```
 1+90+binom(90,2)=4096=2^12,    78+12=90.
```
At equality, after every transcript each remaining branch must have precisely its binary transcript capacity. For a candidate with j lies left and t remaining reads its weight is V(t,j)=Σ_(a≤j)binom(t,a). Whether that candidate says yes or no on the next honest answer, its two successor weights sum to V(t,j). Moving it from the honest-no side to the honest-yes side changes yes weight by exactly binom(t−1,j).

## What a balanced physical query can do

Suppose a transcript has so far read i distinct coordinates once. There are u=78−i unread coordinates and t=90−i reads left. The surviving candidates have 2−l lies left when they disagree in l∈{0,1,2} of the i observed coordinates, with all u unread bits free. This describes every reply string to such queries, not just the truthful path.

A subcube probe fixes b unread coordinates and j observed coordinates, and differs from the tentative observed word on d of those j. Set n=i−j. On the yes subcube its total increment over the all-honest-no assignment is 2^(u−b)W, where
```
 d=0:    W=binom(t−1,2)+(t−1)n+binom(n,2)=binom(89−j,2)
 d=1:    W=(t−1)+n=89−j
 d=2:    W=1
 d≥3:    W=0.
```
The increment for all states is 2^u binom(89,2), by the same binomial sum. Because the two successor weights must be equal, the query must assign half of that increment to yes:
```
                     W=2^(b−1)·3916.
```
If b≥2 the right side exceeds every possible W. If b=1 equality requires d=0 and j=0, i.e. reading exactly one new bit. If b=0 it requires W=1958. The d≥1 cases are too small, while 1958 is strictly between binom(63,2)=1953 and binom(64,2)=2016. Therefore this case is impossible.

Inductively the strategy has no freedom to leave the distinct-coordinate sequence during the first 78 queries. At i=78 no unread singleton remains, and the same balance impossibility rules out the next query. Constant probes cannot repair this (their selected increment is zero or the whole increment). The physical bank realization has exactly subcube tests as its nonconstant two-valued queries, so the obstruction survives arbitrary adaptivity and integer returned counts. It closes neither the upper bound 91 nor the unrestricted two-lie problem; it isolates a case where the enlarged arbitrary-question model is not justified by the tournament-inspired probes.

## Why exactly this perfect-volume size appears

The sphere equality itself is Ramanujan–Nagell:
```
 1+q+binom(q,2)=2^h  iff  (2q+1)²+7=2^(h+3).
```
[Nagell's theorem](https://projecteuclid.org/journals/arkiv-for-matematik/volume-4/issue-2-3/The-Diophantine-Equation-x272n/10.1007/BF02592006.pdf) gives 2q+1∈{1,3,5,11,181}. The q values are 0,1,2,5,90. In terms of r=q−h, the only positive dimensions of a perfect two-lie sphere are r=1 (five repeated probes work) and r=78 (the physical obstruction above). Thus there is no nontrivial perfect-volume match of the two-lie physical dictionary beyond repetition on one bit. This does not classify when a *nonperfect* sphere bound happens to be attainable.
