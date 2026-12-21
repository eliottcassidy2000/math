# An infinite signed one-lie obstruction for even-pool feedback

With n≡2 mod 4 coordinate names and unknown global reporting inversion, the ordinary depth-Q sphere bound is n(Q+1)≤2^(Q−1). The even-pool model requires more: for one possible wrong answer and Q≥4 it necessarily has

    n(Q+1)+2(Q−3) ≤ 2^(Q−1).

This applies to unrestricted even pools and does not depend on whether physical copies can be reread. It is a stronger lower bound, not an upper bound for one-lie feedback.

Fix a first answer, after which each name has one sign at zero errors and the other at one error. On the second query the relative pool is the symmetric difference of the two even pools. If h names have the expected relative second answer, their two signs have spent zero and two errors respectively; since only one error is allowed, only the zero-error sign survives. The other n−h names each have both signs at one error. In r=Q−2 remaining positions the h states need r+1 transcripts apiece and the other states need two per name. The two second-answer branches have h and n−h; both are even, so one has h≥n/2+1. Its transcript demand is 2n+h(r−1)≥n(Q+1)/2+(Q−3). Distinct transcripts are necessary even for adaptive queries: for each viable state, choosing the future error position determines a transcript and different positions give different transcripts. Compare with 2^(Q−2) and multiply by two.

For any prime p≡3 (mod 8), p≥11, set Q=p−1 and

    n = (2^(p−2) − (p+1)/2)/p.

Fermat's little theorem gives integrality, and reducing pn modulo four gives n≡2 mod 4. The ordinary sphere bound holds, with slack exactly (p+1)/2, while 2(p−4) is larger. Thus Q reads are impossible even though raw sphere counting permits them. The first case p=11 gives n=46 coordinate names and Q=10. There are infinitely many examples by Dirichlet's theorem on primes in arithmetic progressions. Each n is realized on the odd half-weight n/2 slab: as in the [even-pool dictionary](./riemann-odd-slab-even-pool-physical-read-budgets.md), a relative pool is an arbitrary proper even set before the second query is constrained by the first.

This develops the two-reply question in the seminar and is the signed counterpart of [the ten-name first-branch obstruction](./gauss-ten-name-even-pool-adaptive-lies-and-erasures.md).

## Fourteen names: no recursive lower bound needed

For n=14 and Q=8 the raw signed count fits (252≤256), but our second-reply bound would require 136≤128. Equivalently, at least eight names land on the larger second branch: eight states have seven possible continuations each, and the other six names have two signed states with one continuation each, for 68 continuations in 64 slots. [Euler's nine-read strategy](./euler-even-pool-fourteen-one-lie-adaptive-gap.md) makes the resulting lower bound sharp.
