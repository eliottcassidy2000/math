# The exact adaptive interval budget for any number of wrong reports

For the 2,097,152-half-gap fixture, hold the inherited ten prime tests fixed. The goal is to certify the actual binary row 161, not identify the row of every completion. Use interval-sum comparisons, with repeat reads allowed and faults counted per report. If up to t reports can be silently wrong and up to e announced erasures occur, then the exact worst-case adaptive budget is

    3t + e + 2 attempts.

For comparison, [Cauchy's sharp fixed-bank budget](https://github.com/eliottcassidy2000/math/blob/a43c2890ccf50d682824356336fb674c102c08e8/research/cauchy-gilbreath-two-million-interval-error-erasure-exact-budget.md) is 4t+2e+2. For two silently wrong replies the adaptive budget is **8**, versus 10 fixed, and for three it is **11**, versus 14 fixed. For one wrong reply the same five-attempt optimum is already known with [distinct, unrepeated intervals](https://github.com/eliottcassidy2000/math/blob/896215629426a8245faacbcda856f52a9290a76f/research/erdos-gilbreath-row161-five-adaptive-noisy-intervals.md); this proof gives all fault counts by allowing rereads. The lower bound itself allows arbitrary exact interval sums.

## Upper bound: two intervals and one global mismatch ledger

Use [the two clean interval checks](https://github.com/eliottcassidy2000/math/blob/ed8c50d4ba527e20570aa857e9fcb5ec776bf41f/research/shannon-gilbreath-two-million-optimal-two-interval-bit-certificate.md): ask whether the half-gap sum is 1 mod 3 on [1094424,1319943) and on [1319933,1319945). A tape that truly passes both checks has the same binary row 161.

Query the first interval until it has t+1 yes reports, then do the same on the second. Ignore announced erasures. Stop and decline certification if the **global**, not per-interval, number of no reports reaches t+1. If each interval reaches its yes quota, each underlying comparison must be yes, even against t errors. On the actual tape all no reports are corruptions, so it necessarily certifies. There are at most 2t+2 yes reports before stopping, and at most t no reports on an accepting path. A rejecting path has at most 2t+1 yes reports before its (t+1)-st no. Both budgets are 3t+2 non-erased attempts. Add e slots for erasures.

## Lower bound: the last t answers can serve two incompatible tapes

Use four pure bad witnesses from the [exact six-pair extraction](https://github.com/eliottcassidy2000/math/blob/5e18c1ea79ebda2cacf39e6e9e211b0694a3028d/research/shannon-gilbreath-two-million-exact-six-pair-omission-graph.md). The two changed raw positions and the cut locations where prefix sums differ from the actual tape are:

| Raw edited pair | Changed prefix cuts |
|---|---|
| 1094423, 1094424 | {1094424} |
| 1319932, 1319935 | {1319933,1319934,1319935} |
| 1319942, 1319943 | {1319943} |
| 1319944, 1319945 | {1319945} |

A half-open interval read is the difference at two cuts. These four cut sets are disjoint, so **any one interval** can distinguish the actual tape from at most two of the four witnesses, even if the sum itself is reported instead of a bit. This remains true when intervals are chosen based on earlier replies.

Suppose an algorithm can always finish within 3t+e+1 attempts. Announce an erasure on the first e attempts. For the next 2t+1, give the actual tape's truthful replies. If the algorithm stops sooner, the same counting argument applies at that earlier point. Among the four bad witnesses, one disagrees with the actual transcript at no more than t positions because there are at most 2(2t+1)=4t+2 distinguishing incidences. The witness can therefore mimic this prefix using at most t silent lies. For every remaining attempt (at most t), now answer truthfully for that witness. The actual tape can mimic the *same* continuation using at most t silent lies, since it has not lied earlier. The erasure pattern and transcript are identical for a certifiable tape and a bad tape. No decision can satisfy both. This proves the lower bound and also applies when rereads are forbidden.

The argument isolates a general use for disjoint prefix-cut witnesses: they cap how many alternatives one measurement can distinguish on the true transcript, and the adversary can switch which tape it follows after the midpoint without exceeding either tape's own fault budget. This is a finite read-cost statement about the verified fixture, not an arithmetic claim about later primes.
