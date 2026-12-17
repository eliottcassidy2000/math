# Sharp one-error feedback and fixed fault budgets on cyclic Lucas windows

Use the guaranteed odd-coefficient support from [the Lucas jet tiling](https://github.com/eliottcassidy2000/math/blob/6c248ae50930df171249674aee05c3d1fdbdb859/research/gilbreath-polynomial-apex-lucas-window-tilings-and-faults.md). Put an arbitrary tape over an alphabet with at least two letters on the known circle Z/N, N=2^m. At depth d in [0,N), a read at start x gives the indexed values on x+A, where A is the set of submasks of d. Each physical start can be read at most once. Ignore all coefficients outside A and allow one entire report to be arbitrarily replaced. Put s=|A| and q=N/s.

**The fixed budget with e arbitrary report errors and f flagged erasures is exactly (2e+f+1)q, if r=2e+f+1≤s, and otherwise impossible. For one error, every adaptive procedure needs at least 2q+1 reads. That adaptive lower bound is sharp for every mask with s≥3 (in the binary submask model this means s≥4).**

This is an exact submask observer, not a theorem for arbitrary unmarked polynomial apices or actual prime gaps. The odd support is retained as indexed information; if other even coefficients report additional sites, their extra information can reduce the budget.

## Translate partitions and fixed lower bound

Let B be the submasks of (N−1) XOR d. The sum map A×B→Z/N is bijective by disjoint binary digits. For each a in A, the starts B+a are an exact partition of tape positions by the windows A+b+a. The start sets themselves also partition the starts. Thus r distinct such banks cover every position r times, enough for unique per-site correction, since at most e of its readings are wrong and f are erased.

If a site occurs in at most 2e+f windows of a fixed bank, compare a zero tape to one differing only there. Mark as erased up to f differing reports, and split the remaining differing reports equally enough between the two possible tapes to stay within e lies each. The same transcript is possible from both. Every successful fixed bank must therefore cover each site at least r times; counting incidences gives rq. If r>s, even the full bank has no such cover.

## Adaptive lower bound for one error

On the all-zero transcript, every position must have been read at least twice before the strategy stops: a single hit can be replaced by zero on an otherwise single-mark tape. If the worst-case budget were 2q, the all-zero branch would therefore have exactly 2q reads, with every site covered exactly twice. Choose any site of its last read and put a mark just there. The one earlier read of this site can be hidden by the one error. Thus both inputs reach the same final query, where a report showing the mark is clean for the marked tape and is one error for the zero tape. The transcripts are indistinguishable. This argument applies to all submasks, not just intervals, and does not assume the first two rounds are tilings.


## Optimal feedback for every mask

Read two disjoint partition banks. If their answers agree at every site, the tape is determined. Otherwise select one disputed site. Its two reports give two distinct values. At least one report is wrong, so in each possible tape **exactly one** of these two specific reports is wrong. Once that report is identified, all the remaining reports are clean and cover the full tape (every site was covered twice). Thus the whole ambiguity consists of at most two tapes. Read any unused window containing that one disputed site: there are s available physical starts containing it, of which exactly two have been read. This last report is clean, and it resolves the entire tape. No need to cover the whole disputed intersection.

At depth 5 on a sixteen-site circle, this gives **12 fixed or 9 adaptive** reads, despite the fact that no two canonical translate partitions have a third window covering every site of every overlap. Covering one marked site is enough because its value decides which whole report was false.

## An upper bound with e errors and f erasures

For e≥1 and r=2e+f+1≤s, first read 2e+f disjoint partition banks. At every site there are at least 2e nonerased copies. If more than 2e copies survive or at least one symbol has strict majority, that site is uniquely decoded under the error promise. An ambiguous site must have exactly 2e reports left and split e–e between two symbols; all f erasures have already occurred. For either proposed value, the e reports supplying the other value exhaust the global error allowance. Removing those reports leaves clean coverage everywhere: per-site available multiplicity was at least 2e and at most e reports were removed. Each symbol thus names at most one tape. Read an unused window through that site; it is clean and not erased. This gives the uniform upper bound **(2e+f)q+1**, without claiming arbitrary adaptive optimality when e>1 or f>0.

The architecture connects [first-row eta feedback](https://github.com/eliottcassidy2000/math/blob/912990e025994803417d08dccbaa46e000bc0064/research/heraclitus_gilbreath_eta_first_row_fault_budget.md), which spends the error before making a last query, with the [sticky-versus-refreshed fiber test](https://github.com/eliottcassidy2000/abstract-structures/blob/4f282875ff01e1027aeb5ddb4ede62ad8cb4a73d/abstract-concepts/sticky-versus-refreshed-fibers-under-symmetric-compression.md), which warns against discarding the identity of the offending report. Compare the [classification of optimal fixed cyclic banks](https://github.com/eliottcassidy2000/math/blob/bb2b19e873d9e84fd01b8f9569b67e737e3d20cd/research/gilbreath-lucas-all-optimal-cyclic-banks-and-forbidden-starts.md) when some starts are unavailable; the feedback proof here assumes unrestricted distinct physical starts.
