# The exact second-best one-spike batch schedule

[Euler's optimum](https://github.com/eliottcassidy2000/math/blob/dbf9163d8dff5d40c0cc169b02a1998de163f8eb/research/euler-gilbreath-one-spike-optimal-batch-schedule.md) balances every available positive batch and puts the larger ones first. The entire runner-up problem reduces to at most **five explicit schedules**, independent of the read budget or number of batches. In particular the best reordered version of the optimal multiset can be much closer to optimal than either a last-position reorder or an unbalanced allocation.

For a list S=(a_1,…,a_h) let C(S)=Σ_(j=1)^h∏_(i=1)^j(2a_i), its exact cyclic-run capacity. Fix n positive reads and a cap b on the number of batches. Let h=min(n,b), n=ah+r, ℓ=h−r, and write x^j for j copies of x. The best list is B=( (a+1)^r, a^ℓ ). The second-best **distinct ordered positive list** is the largest capacity among the applicable candidates:
```
class                 candidate                                    condition
fewer batches         balanced, n reads in h−1 batches             h≥2
same multiset         B with the boundary pair swapped             r≥1
undo high tie         (a+2,(a+1)^(r−2),a^(ℓ+1))                     r≥2
undo low tie          ((a+1)^(r+1),a^(ℓ−2),a−1)                     a≥2, ℓ≥2
undo unequal pair     (a+2,(a+1)^(r−1),a^(ℓ−1),a−1)                 a≥2, r≥1
```
If none is applicable there is no runner-up among lists using exactly n reads. If unused reads are permitted, add the balanced optimum with n−1 reads under the same batch cap. The boundary-swap candidate loses exactly 2[2(a+1)]^(r−1) cyclic runs. For ten reads in three batches the optimum is (4,3,3) with 344 runs; the runner-up is (3,4,3) with 342, not (3,3,4) with 330.

## Why no other schedule can win

For fewer than h batches, Euler's strict improvement on splitting shows that the maximum occurs at h−1, and Euler's balancing theorem gives that list. For a permutation of the same multiset, start at the optimum and reach the permutation by moving larger entries right across smaller entries. Such a sequence exists by reversing ordinary adjacent sorting. The first strict move necessarily swaps the unique kind of boundary between the two sizes, and every further strict move reduces capacity. Its loss is twice the size difference times the preceding prefix product, from the local identity F_x(F_y(T))−F_y(F_x(T))=2(x−y), where F_x(T)=2x(1+T).

Now take any other multiset on h batches. Sort it, and repeatedly balance an earlier large entry x with a later small entry y, x−y≥2, replacing them by x−1 and y+1 and sorting again. Each move strictly increases capacity by Euler's nonadjacent exchange, and decreases the sum of squared sizes, so eventually it reaches B. The last unbalanced predecessor therefore has capacity at least that of the original schedule. Undoing its final balancing starts from precisely one of three unordered pairs in B: two higher values, two lower values, or one of each. These give exactly the last three rows. Evaluating their sorted lists already gives the best arrangement of each such multiset, completing the proof.

A complete enumeration of positive compositions for n≤15 checked both largest capacities at all 120 budget/cap pairs. The closed test above does not require enumerating lists or running the capacity recurrence. The result is a robustness margin for the noiseless one-spike synthetic observer, not a prime-gap statement.
