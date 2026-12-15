# An arbitrary finite unit collar needs only linearly many prime factors

In the [unbounded CRT collar example](https://github.com/eliottcassidy2000/math/blob/924c7cece1ce528b2a7cbcdb30fe2f06cd46f462/research/gilbreath-wheel-unit-collar-unbounded-crt.md), replace one prime per sign word by one prime per first-divergence cylinder. For every L≥2, a squarefree wheel with **L prime factors** has one state surviving L−1 unit steps but not L, although each prime projection is permanently viable. The proof uses the stated clean forward collar of 3 for primes above 13.

Choose L distinct primes p_i>2L+17. The intended shared surviving path is all plus through step L−1. For i<L, set the entrance phase c=0 at p_i and impose zero label at step i on the cylinder beginning with i−1 pluses and then minus. The label formula at time t is
```
a_t=a+t g+Σ_(j=1)^t (t+1−j)(c+j)s_j.
```
Once a is eliminated by the required zero at i, each label on the all-plus path through max(3,L−1), except the one at i, excludes at most one g (its coefficient is t−i). At i the label difference between the all-plus path and the killed cylinder is 2i≠0. Thus choose a g giving a locally viable all-plus prefix and killing the entire unwanted cylinder, independent of its suffix.

At p_L set c=−L, so the last sign has coefficient zero at step L; set its label to zero on the path whose first L−1 signs are plus. This kills **both** last extensions with one prime. The intended prefix survives by the same independent forbidden-slope count. To guarantee permanent local viability at p_L as well, also protect the local path with its first sign minus and the remaining signs plus through max(3,L). At the exceptional time L it has label difference 2L(L−1)≠0, while every other time excludes at most one g. The two protected lists together have fewer forbidden values than the prime size. Every local state therefore survives three steps. CRT combines the three entrance coordinates. Every length-L word either lies in a first-divergence cylinder or in one of the two collapsed final extensions. Nevertheless the all-plus path of length L−1 is clean.

At L=1 two factors suffice by using opposite forced signs; one cannot suffice if its prime projection is itself permanently viable. The proof exploits both a named branching cut and a zero clock phase; it does not say that L is the minimum for general L or supply consecutive-prime paths.
