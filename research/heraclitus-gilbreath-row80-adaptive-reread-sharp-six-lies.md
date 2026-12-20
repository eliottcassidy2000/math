# Sharp adaptive reread budgets for up to six wrong row-80 interval replies

Use [Hadamard's 24 disjoint displacement witnesses and 24-cut circulants](https://github.com/eliottcassidy2000/math/blob/7f078d3213ff4dd48ccf6ddcd28f44a08fc9b94e/research/hadamard-gilbreath-row80-fixed-interval-mixed-fault-circulants.md), in the same 262,144-gap, linked-47-wheel finite fixture. An observer must accept the actual row and reject every bad row. Allow interval rereads, t silent errors and e announced erasures. For 1 ≤ t ≤ 6, the sharp adaptive count is **13t+12+e**. Thus two wrong replies and no erasures need **38**, not the previous 49-attempt upper bound. The lower bound applies even to adaptive exact interval sums. The upper bound uses only equality to actual mod-3 sums.

## Lower bound: disjoint witnesses, then a shared tail

Spend the e announced erasures first. Give 12(t+1)−1 honest reference replies. Each interval can distinguish at most two of the 24 witnesses, because its two endpoints lie in at most two of their disjoint displacement supports. Thus some witness has disagreed at most t times. Follow that witness honestly for the next t queries. The reference can mimic this tail with at most t lies; the witness can mimic the initial segment with at most t lies. This proves the lower bound 13t+12+e, including when queries repeat or the alphabet is exact integer sums. A stop before the full ambiguous transcript is no help because every prefix of it is ambiguous as well.

## Upper bound: buy a smaller cut bank and retest the reported mismatches

Compared with [Euler's degree-2t bank with one recheck](https://github.com/eliottcassidy2000/math/blob/d91e9c095e8e624e663318946190ce9a863a8fca/research/euler-gilbreath-row80-many-lies-one-recheck.md), use a degree-(t+1) bank of 12(t+1) distinct intervals. The true reference has zero mismatches and every bad row has at least t+1. Obtain all these answers, retrying announced erasures, and write b for the number of reported mismatches. If b=0 accept; if b>t reject. On an ambiguous path distribute exactly t additional reads as evenly as possible among the b reported mismatch intervals. Accept iff at most t−b of the new reports mismatch.

On the reference this is immediate: b lies were already spent. On a bad tape let c of the b reported mismatches be spurious. The first bank used at least t+1−b+2c lies: there are c false mismatches and at least t+1−(b−c) suppressed genuine mismatches. Thus only b−1−2c additional lies are available, and c≤floor((b−1)/2). For b≤2, c=0. For b≥3 and t≤6, no interval receives more than two rechecks, so spurious positions cost at most 2c from the t predicted mismatches. Counting both effects, the bad tape must still report at least t−2c−(b−1−2c)=t−b+1 mismatches, as needed. Retry every announced erasure; this adds at most e attempts, including erasures of rechecks.

## Beyond six lies

The same lower bound holds for all t≥1. As a conservative extension, for 7≤t≤22 keep degree t+1 and distribute q rechecks as evenly as possible. The smallest sufficient q in a given branch b is the least q satisfying, for every 0≤c≤floor((b−1)/2),
```
q - floor(q/b)*c - min(c,q mod b) - (b-1-2*c) > t-b.
```
This gives the following upper bounds (add e), not claimed sharp above six:
```
t        7    8    9   10   11   12   13   14   15   16   17   18   19   20   21   22
checks 104  117  131  144  158  171  185  198  212  225  239  252  266  280  293  306
```
The formula enumerates at most t branches, not alternate prime tapes, and remains valid under the original cut-bank distance certificate. It does not establish the same cost without rereads or say anything about infinite Gilbreath.
