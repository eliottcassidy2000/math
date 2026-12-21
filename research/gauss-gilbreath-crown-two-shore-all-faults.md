# The crown's exact two-shore read law

Let R be any finite relation supported on two shores. A query reads the **whole named coordinate on just one shore**, with independently faulty repeats allowed. Responses may be wrong at most t times in total. Suppose R has a turn: some valid pair (r,c) has a distinct valid neighbor sharing its row and another sharing its column. Then

* the sharp adaptive worst budget is **3t+2**;
* the sharp fixed budget is **4t+2**;
* on truthful transcripts, the minimum worst cost of a strategy still protected against t faults is **2t+2**; the same strategy attains this and the adaptive worst optimum.

The six accepted pairs of the [Gilbreath determinant-two crown](https://github.com/eliottcassidy2000/math/blob/3bc3f96c0614160dbb7e9d573a030d9753653982/research/riemann-gilbreath-cap-six-full-crown-determinant-two.md) contain a turn at every accepted corner. A physical one-shore read actually achieves a full trit: the third half-gap of the three prefixes 3263,3245,3623 is respectively 6,4,2; the second half-gap of the suffixes 453436,615436,633436 is 5,1,3. Thus the theorem covers arbitrary one-shore reports (a whole trit dominates any deterministic coarsening) and is attained by two named gap sensors with repeatable independent reports. It does not permit a query reading both shores.

## Adaptive upper bound

Read one shore until a unique row can still fit the lie budget. Let s be the number of reads used at this first decisive step, and let b be the count of reports for the winning row. Every other row can have at most s−t−1 votes. Some losing row had at least s−t−1 votes just before the decisive query, since before that query it was still possible. Its votes and the winner's are disjoint, so b≤t+1. This remains valid if a faulty reading is outside the row alphabet. Moreover s≥t+1 and the true row has exactly s−b errors among those reads.

There are at most a=t−s+b lies left. Read the column until a unique value is possible, using at most 2a+1 additional reads. The total is at most 2t−s+2b+1≤3t+2. On a truthful transcript the row and column stages each finish in at most t+1 reads (if a shore has only one possible value, no queries are required for that stage).

## Lower bounds

Answer truthfully as the chosen turn until the first shore has been queried t+1 times. A correct strategy cannot stop earlier: a neighbor on either shore can explain a transcript having at most t reads on the differing shore. Say the other shore has been queried s≤t times by this point. Keep only the true pair and the neighbor on the **other** shore. Their remaining lie allowances are t and t−s. An adversary can keep both alive for (2t−s) further questions, answering each separating question as one of the two candidates so as to spend one allowance of the other; nonseparating reads do not reduce either allowance. The total sharp lower bound is (t+1+s)+(2t−s+1)=3t+2. The same truthful turn forces at least t+1 reads on each shore even on clean replies. In a fixed bank each shore needs at least 2t+1 copies to distinguish the pair differing just there, since otherwise they have intersecting error balls; two majorities attain the bound.

## Repeated crowns with one shared fault

For N independent crown sites on a wheel, if the fault budget is one **in total**, and each query reads one shore at one site, the exact adaptive cost is **4N+1**, versus **6N** fixed. Process sites consecutively using the t=1 strategy. Its clean cost is at most four and its overall cost at most five, so at most one site can go above four. At the product of named turns, every protected protocol needs four queries per site on the truthful transcript. If it terminates in exactly 4N, flip the final answer to the value of the neighbor differing in the queried shore. The turn and that neighbor then both remain viable with one mismatch each, so a further query is necessary.

These read bounds describe the finite wheel observations; no prime occurrence follows from them.
