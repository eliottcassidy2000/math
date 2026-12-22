# One erased divisibility probe: eight adaptive questions versus sixteen fixed

For [Gauss's seven single-residue apex readout](https://github.com/eliottcassidy2000/math/blob/28ef79501df9e033592ca7367a5edf64eb0ad480/research/gauss-gilbreath-1440-single-divisibility-apex-budget.md), assume the same promised successful tapes of the 1440 witness. Restrict to switch-site single-residue probes, merging identical answer columns; no column may be read twice. With one announced erasure, the exact worst-case budgets are **8 adaptive** and **16 fixed**. The lower bound 8 still holds if arbitrary offsets are allowed, by erasing the first query and using the seven-question noiseless bound.

## Fixed lower bound and two optimal banks

For each pair of successful tapes with opposite apex, form the set of probes at which their answers differ. A fixed bank must meet every such set at least twice. The following eight size-two sets occur; entries are (prime, half-offset), where a probe returning the same answer column may be substituted.
```
(19,576)  (19,579)
(19,579)  (19,5199)
(23,4041) (23,4044)
(29,2886) (29,2889)
(31,7506) (31,7509)
(41,576)  (41,579)
(43,1731) (43,1734)
(43,5196) (43,5199)
```
They force 15 distinct columns. But the three-set `{(13,1731),(13,6354),(43,1731)}` also occurs and only one of its probes is in those forced 15. Add either prime-13 probe: both choices meet every opposite-apex set twice, and those are the only two optima. One unannounced wrong reply is impossible without rereads even if all columns are queried, by any size-two witness.

If repeated columns are allowed, fixed distance d requires exactly 7d probes for every integer d≥1. Of the eight two-sets, seven can be taken pairwise disjoint by dropping one of the overlapping prime-19 sets. Each chosen two-set requires at least d total probes on it. Repeating the noiseless seven-probe bank d times attains the bound. Thus one erasure costs 14 fixed probes in the repetition model, while one wrong answer costs 21.

## Adaptive eight-probe witness by exact recursion

Use F,U,A,B,X from the linked seven-probe note, with X=bank(True). At an un-erased branch, previous successful probes are constant on the surviving support. Only the announced-erased column needs to remain excluded explicitly. The following recurrence both certifies existence and reconstructs a decision rule by taking any successful probe at each state.
```python
from functools import cache
C=list(X)
@cache
def ok(S,d,e,b):
    if not(S&A and S&B): return True
    if d==0: return False
    for i,c in enumerate(C):
        if b>>i&1:continue
        T=S&c
        if not T or T==S:continue
        if e and not ok(S,d-1,e-1,b|(1<<i)):continue
        if ok(T,d-1,e,b) and ok(S^T,d-1,e,b): return True
    return False
assert not ok(U,7,1,0)
assert ok(U,8,1,0)
```
To verify the fixed claims, form C-columns on all opposite-A versus B tape pairs, confirm the displayed sets occur verbatim, then check the two proposed banks' minimum opposite-apex distance directly. This is a lower-cost output readout, not a prime provenance or Gilbreath-wall certificate.
