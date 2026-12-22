# Shared interval incidence: one silent lie and arbitrary announced erasures

Extends Kaczynski's three-register one-lie reader and uniform circular slack theorem (087633f2bb518b617d2d694810b41caecd030af8), and the arbitrary shared-line erasure law (ba0e6dec50d9ae9275d6c32f05bcf16974b8d5ea).

## Exact mixed-fault theorem

Every physical query has a distinct name and returns a tuple of the registers on a contiguous interval of one ordered demand set. It may be attempted only once. Assume a nonempty unknown register set, and a common baseline with, for each individual register, a different admissible vector unchanged at every other register (e.g. the padded fixed-p Jordan model). Assume every register belongs to at least e+3 named reads.

Let K2(e) be the maximum, over deletions D of at most e physical names, of the minimum number of surviving intervals needed to cover each register twice.

With one silent erroneous tuple and at most e announced erasures, the exact worst-case number of attempts is

    e + K2(e) + 1.

If some register has fewer than e+3 readers, recovery is impossible: erase up to e of its readers and the remaining at most two truthful tuples can be split into two mutually confusable reports of baseline and its singleton variant.

## Upper bound

Greedy interval multicover: at the leftmost register with fewer than two successful reads, choose an unused interval covering it and reaching farthest right. On an announced failure delete that name. After reporting success, count the interval independent of its returned values.

This greedy sequence is a minimum double-cover of the final surviving names. Exchange proof: at each step a minimum completion extending the already chosen intervals must have another interval covering the current deficient register. Replace that interval by the greedy one. Any lost demands to its left are satisfied by the already chosen reads; no right demand is lost. With live erasures the choices agree with greedy for the final deleted set, since each name was tested in preference order and any failed choice was removed. Therefore at most K2(e) successes occur.

With no disagreement all registers are correct. Otherwise a disputed register has one corrupt and one truthful tuple (the sole silent lie is spent). A third, distinct, nonerased reader covering it identifies the corrupt physical name. Find that third reader by trying still-unused names, spending at most the remaining erasure allowance. Discard the entire corrupt tuple; the double-cover still contains one correct read per register. The added successful read is only one, even when the wrong report corrupted many registers. All erasures together cost at most e.

## Lower bound, even with adaptive data-dependent choices

Choose a static deletion set D attaining K2(e). Follow the baseline, erasing queried members of D, until K2(e)-1 nonerased answers arrive. A double cover is impossible at that threshold. Before it, the baseline cannot be certified with one lie: any register read at most once can be changed by its singleton alternative, explaining the same transcript with at most one lie.

Spend every remaining announced erasure at the threshold. Choose a register currently read at most once. If the next nonerased query omits it, the baseline and its alternative remain confusable. If the next query contains it and there was exactly one previous read, give the alternative value on just this register and baseline values on the rest. The new transcript is one lie away from BOTH possible inputs. If there was no previous read, even a truthful answer leaves both inputs confusable. In every case another successful attempt is required. Thus at least K2(e)+1 successes and e erased attempts are necessary.

This lower bound uses no order or contiguous-support assumption. Only the upper greedy equality uses interval geometry.

## Finite replay and scope

Exhaustive subset enumeration and greedy comparison on 3,000 seeded random finite interval families, 2--7 registers, 4--10 reads, multiplicity 1--3, verified the greedy multicover. Independent minimax on 164 feasible seeded binary-register interval instances (1--4 registers, 3--8 distinct query names, e=0 or 1) with the full candidate masks for zero or one silent lie verified e+K2(e)+1 exactly. Duplicate supports are allowed under distinct physical names. In the minimax, a returned tuple v updates the zero-lie mask A to A intersect M_v and the one-lie mask B to (B intersect M_v) union (A minus M_v). Announced erasures leave both masks unchanged and decrement e. The replay uses every possible tuple on a covered support.

The formula is not a result about aggregate interval sums or prime adjacency. The single-register witness condition is essential to its sharp lower bound.

## Archive cross-connections

* Literal one-wrap table fixed noisy reads (498606aaa770c35cf1fce01e3f6f597de7de6226) dualize the geometry: a physical product is a point and the distinctions to be covered are intervals. Here reads themselves are intervals. Both admit interval multicover, but only here does one disputed register name an entire corrupt tuple.
* Hidden fourth-view median seam (a6beda53a0c1d44622247b824ff7105c446c0d16) preserves local restrictions while the obstruction lives in simultaneous gluing. Here two readings can be jointly ambiguous and one third named view determines the discrepancy globally because only one physical name is corrupt. Not a general splitting theorem for arbitrary subspaces.
* Rule 90 third-sheet collision (4ec25fdd5ff32b69cbad35b7b6b464a6479d9362) has identical aggregate pair counts but different third intersections. The current repair depends on retaining one sitewise disputed coordinate rather than aggregating reports; it explains why adding a scalar pair tally cannot simply replace a named tuple.
