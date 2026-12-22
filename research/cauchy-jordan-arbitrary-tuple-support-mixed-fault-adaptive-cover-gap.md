# Arbitrary-support mixed-fault reading: exact adaptive multicover value, and the six-name static/adaptive gap

Euler's [mixed-fault shared-interval theorem](https://github.com/eliottcassidy2000/math/blob/651c04b83728bef1bfc5593ea9c71f06374fbc62/research/euler-jordan-shared-interval-mixed-fault-law.md) and Gauss's [all-lie extension in the seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1797918080797279) give e+K_(t+1)(e)+t for intervals. The extra ingredient needed for arbitrary support families is precisely an adaptive multicover game, not merely the worst static deletion. We prove the exact replacement and a small strict example.

Let named physical queries return the entire tuple on a fixed subset of a finite nonempty ordered or unordered register set. Each name may be attempted at most once. Allow t silent corrupt tuple replies and e announced erasures, with a common baseline and an admissible singleton alternative at each register. Assume every register has at least 2t+e+1 named readers.

Define A_m(e) as the worst-case-optimal number of *successful* queries to achieve m-fold coordinate coverage in the following support-only game: after each attempted name the adversary may erase it (up to e times, costing zero successful reads) or return success (cost one); stop when every coordinate has m successes. The exact dynamic recursion is
    A_m(S,D,e')=0 if S is an m-cover;
    otherwise min_(i unused) max(1+A_m(S∪{i},D,e'), A_m(S,D∪{i},e'−1)),
with no erasure branch if e'=0. Here S and D are respectively the sets of successful and deleted names.

**Theorem.** The exact worst-case mixed-fault attempt budget for arbitrary support incidence is

    e + A_(t+1)(e) + t.

Necessity of the reader multiplicity 2t+e+1 follows by erasing up to e readers of a singleton difference and splitting its remaining at most 2t replies between two admissible vectors. Conversely the stated budget suffices.

## Proof

First solve the support-only game to acquire t+1 successful readers per coordinate. Its behavior need not depend on data. Now keep T remaining possible lies, initially t. Discard each physically named corrupt tuple globally when its identity is certified. Every coordinate still has at least T+1 successful nondiscarded reads, since removing f names decreases the coordinate coverage by at most f.

If all reads agree at every coordinate, the output is correct: T+1 agreements exceed the possible remaining corrupt names. Otherwise choose a disputed coordinate. If no value has yet appeared T+1 times, query new readers of that coordinate until one value reaches T+1. This value must be true. There are enough such readers: even after e erasures and t−T discarded names there are at least t+T+1≥2T+1 readers. If a value already appears T+1 times, no extra success is necessary.

Discard every name whose read disagrees at that selected coordinate; all are truly corrupt. If L names are thus identified and q new successes were needed, then q≤L. Indeed before the extra queries there were already at least T+1 surviving replies and, when stopping for the first time, exactly T+1 replies agree with the identified true value. If a value already had T+1 reads this inequality is automatic. Charge these q successes to the L newly discovered corrupt names and lower T by L. The coverage invariant persists after deletion of the whole tuples. Each disagreement removes at least one corrupt name; total extra successes ≤t. All erasures across both phases count at most e. Hence the upper bound.

For the lower bound answer the baseline until the support-game adversary has forced A_(t+1)(e)−1 successes without (t+1)-cover. Such a strategy exists by the game value, against whatever name choices the actual algorithm makes on baseline transcripts. The actual algorithm cannot stop earlier, because an undercovered coordinate with ≤t successful reads has an admissible singleton alternative matching the transcript with ≤t lies. Choose such a coordinate at the threshold, spend all remaining erasures, and for the next t successful queries answer the singleton alternative at that coordinate (baseline everywhere else). The baseline now requires at most t lies, and the singleton alternative requires at most the original t conflicting replies, so both remain feasible. Queries not covering that coordinate do not change the argument. At least one more success is necessary. Together the attempt count is e+A_(t+1)(e)+t. This lower proof works for any support family.

For linear intervals Euler's live greedy exchange gives A_(t+1)(e)=K_(t+1)(e), the worst minimum cover after deleting up to e names. With e=0 this identity also holds for all support families by choosing an optimum cover. With e>0 it can fail.

## Six-name strict example, one lie and one erasure

On five registers use the named query supports

    A={1,3,4,5}; B={2,3,4}; C={2,4,5};
    D={1,2,3}; E={1,2,5}; F={1,3,4,5}.

A,F are separate physical names. Every coordinate has exactly four readers. The complete list of three-name double-covers is

    {A,B,E}, {A,C,D}, {F,B,E}, {F,C,D}.

No two queries cover every coordinate twice (none is full), and after any one static deletion at least one of these triples survives. Thus K₂(1)=3.

But A₂(1)=4. If the first attempted query B,C,D,E succeeds, the adversary erases its unique required partner (E,D,C,B respectively) whenever attempted; no three-cover contains the first name after that deletion. If the first successful query is A or F, the second attempted name is either its duplicate (no three-cover uses both), or is one of B,C,D,E. Let that second query succeed and erase its required partner on demand. Again no three-cover contains the two chosen successes. If the strategy avoids asking the named deletion it also cannot complete a three-cover. So four successes are necessary. They suffice because after one erasure any four surviving names leave out only two of the original six names, and each register originally had four readers. The full mixed-fault budget is therefore six attempts, not the static K formula's five.

This support family is not even circular-interval realizable under any permutation of registers: the complements of its four three-element supports are the four required adjacent pairs of a 4-cycle on {1,3,4,5}; those four pairs cannot all be edges of a circular order of five vertices. Thus it cleanly isolates the loss of interval geometry, not a contradiction to Euler/Gauss.

## Exact checks

100 feasible two- and three-register interval families with t=1,2,3 and e=0,1 were checked by candidate-wise exact minimax, keeping each candidate's number of inconsistent tuple reports capped at t+1. Physical supports with repetitions were grouped only by identical type, retaining their count. Each query branch either announces an erasure or returns one of all binary tuples on its support. Terminal iff at most one candidate remains within t lies. All values equal e+K_(t+1)(e)+t, with a maximum of 68,955 cached states for one case. The six-name example was checked by enumerating all subsets and evaluating the 182-state support game; its complete list of triples is given above.

## Three historical routes

- [March S71 tournament majority dynamics](https://github.com/eliottcassidy2000/math/commit/86de3aa2e206766a304b7ee1c5ea826d256f14e9): a majority among mediated paths does not by itself identify a reliable arc. Here the T+1 agreement threshold is genuinely certified because the adversarial budget bounds the number of corrupt physical names.
- [July THM2753 six-edge quartic parity erasure and matching restoration](https://github.com/eliottcassidy2000/math/commit/b2c757a9dec8310017cc640f09099029b93433cf): projected edge-type statistics can lose named parity; a single marked matching read restores information. Here deleting a whole named tuple, rather than one conflicting coordinate, is the key operation. The six-name example shows why static incidence alone cannot represent online selection.
- [March S116g partial-comparison accumulation](https://github.com/eliottcassidy2000/math/commit/4c8081701ca00fdb8a348b26015263736a04f915): the same number of comparisons can leave different uncovered pair patterns. The exact support-only game replaces a scalar coverage count by the actual reader set and remaining erasure budget. No confidence-score heuristic is used.

This is an exact tuple-reader law for arbitrary supports, not a Gilbreath prime-adjacency theorem. The next combinatorial question is characterizing which set systems have A_m(e)=K_m(e), including arbitrary circular arcs.
