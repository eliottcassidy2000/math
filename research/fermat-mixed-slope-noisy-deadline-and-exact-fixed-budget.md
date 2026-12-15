# Noisy mixed-slope reads: the exact deadline and report budget

Use the [full shared-parent square fiber at the mixed-slope digit](https://github.com/eliottcassidy2000/math/blob/87e44107188ad18cd5a38a88f8c8309af461debf/research/fermat-mixed-slope-optimal-one-delay-resonance.md). At a prime p≥11, the unknown z ranges over the nonzero squares. The present read is fixed and trusted; reports are whole delayed reads at digit 4e+1. Put D=ord_p(4). Allow at most one report at each positive lag. We distinguish the inverse-pair residue, not the side within it.

A lag has phase q=4^lag. The phase q=1 is blind. At every other phase the normalized read is αz+β(1+q)z², with α and β nonzero. The phase q=−1, when available, is injective. For any other phase q≠±1, some pair ties because −α/[β(1+q)] is a sum of distinct nonzero squares. And a pair can never tie in *two* different nonblind phases: its nonzero pair sum would have to equal two different targets.

## Exact distance, and why adaptivity cannot beat the deadline

For a fixed bank of size N, let B be its number of blind reports, and c_q its occupancy in each nonblind, nonresonant phase. Then its exact distance is
```
N − B − max_{q≠±1} c_q,
```
taking the maximum as zero if the bank has no such reports. This follows by choosing a tying pair in the busiest nonresonant phase; the same pair agrees in all blind reports. Resonance contributes to distance without contributing any possible tie.

Read every lag from 1 through H. Phase 4 is nonresonant since p≥11; its class has maximal occupancy ceil(H/D), and there are floor(H/D) blind reads. Therefore the exact deadline distance is
```
d(H) = H − floor(H/D) − ceil(H/D).
```
The earliest deadline tolerating f wrong reports and s erasures is the smallest H with d(H)≥2f+s+1. This is optimal even if offsets may be chosen adaptively under that deadline: if the condition fails, two full transcripts from all H possible lags can be corrupted into one common transcript with the stated budgets, and any adaptive choice sees a subsequence of it. Reading all H lags attains the deadline bound. The argument does not assert an optimal adaptive *number* of reads under a later deadline.

## Exact static minimum number of paid reports by a deadline

Discard the blind lags. Let R be the number of resonant lags available by H, and now let a_q count all available lags in each nonblind, nonresonant phase. A fixed budget of N reports can achieve target distance d if and only if N≥d and
```
N ≤ R + Σ_{q≠±1} min(a_q,N−d).
```
Select as many resonant reports as useful, and fill the other places under the cap N−d in each remaining phase. The inequality is both a construction and a necessary capacity bound, because otherwise one phase ties too many reports. This gives the exact static latency/payoff curve with one reading per lag, not one per phase and not unlimited re-reads of the same timestamp.

At 641, D=32. For one wrong report, the earliest deadline is lag 4 with four reports. A fixed bank of only three reports needs three resonant lags, first available at 16, 48, and 80. Fifteen errors first become correctable by lag 34, rather than lag 32: the blind report and the returning heaviest phase cost two steps. At 73 the order is 9, so there are no resonant lags and no fixed three-report bank can correct one error at this precision. The full-deadline formula was checked by enumerating all square-residue pairs through H=100 at 11, 73 and 641. None of these local recovery bounds is a statement about rational orientation lifts or Fermat primality.
