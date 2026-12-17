# The even-color counterpart to Petersen's abstract circuit law

In the [odd-color register law](https://github.com/eliottcassidy2000/abstract-structures/blob/a0d1f5c16afca93d694b2164204f4f6caf6c39ee/abstract-concepts/odd-color-closed-circuit-full-block-law.md), the optimal block reads each singleton and pair once. In the same abstract model with even n>=4 and x_1+...+x_n=0 over an arbitrary abelian group, the optimal full block instead reads each singleton **twice** and each pair once. The exact universal budgets at every distance d divisible by 2n are
```
reports = (n+3)d/4,
cost = (3n+13)d/2,
```
where a singleton costs 8 and a pair costs 6. At n=6 the full block has distance 12, 27 reports and cost 186. The statement concerns abstract measurements, not their realization by circuits of a larger graph.

## Lower bounds

Let S and P be the total singleton and pair counts. The all-one binary word is allowed when n is even. It is detected only by singletons, so S>=d. Average the weight-two binary words to get
```
(n−1)S + 2(n−2)P >= binom(n,2)d.
```
Equivalently P >= n(n−1)d/[4(n−2)] − (n−1)S/[2(n−2)]. Substituting this in S+P and 8S+6P gives a positive coefficient of S in both bounds for n>=4. Their common optimum is therefore at S=d and P=(n−1)d/4.

## Upper bounds over every abelian group

Use two copies of each singleton and one of each pair. A word with all n marks nonzero already gives 2n hits. Support size s=1 is impossible, while 2<=s<=n−2 gives at least 2s+s(n−s)=s(n+2−s)>=2n. For s=n−1>=5 the pairs between the support and the single zero already contribute n−1, giving total 3n−3>=2n. The remaining case n=4,s=3 gives at least 6+3=9 hits. The lower bound 2n is attained by two opposite nonzero marks (two copies of each of their singletons and all pairs from that support to its complement). Repeating the block proves both exact formulas.

## Integral obstructions between full blocks

A bank attains either displayed linear bound only if S=d and every weight-two word has exactly d hits. Write s_i for the singleton counts, p_ij for pair counts, and t_i=s_i+sum_j p_ij. The two-word equality forces
```
2 p_ij = t_i+t_j−d,
2 s_i = (n−3)d/2 − (n−4)t_i.
```
The first relation gives even d and all t_i of the same parity. Since n is even and sum t_i=(n+1)d/2, in fact d must be a multiple of 4. For n>=6, the two linear bounds cannot be tight at d=4. Here the mean t_i is 2+2/n; if the t_i are odd, p_ij>=0 permits at most one t_i<3, so their mean is at least 3−2/n, a contradiction. If they are even, some t_i>=4, which forces s_i<=5−n<0 in the second relation.

For n=4 the distance-4 block *is* possible: one copy of each singleton and three pairs forming a star on the four colors. The star crosses each balanced two-set cut twice, so words with support two have four hits. A support-three word cannot have a vanishing pair among its three nonzero marks, since its remaining mark would then vanish. Its pairs meeting the zero also do not vanish, and support four is detected by the four singletons. Thus the bound is sharp for all multiples of 4 when n=4.

The qualitative parity difference is that the odd-color all-one vector is forbidden by the zero-sum equation. Once it becomes admissible, it forces extra singleton redundancy even though the weight-two test still has the same geometry.
