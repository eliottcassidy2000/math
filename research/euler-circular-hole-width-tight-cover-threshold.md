# Arbitrary circular hole width: exact first activation threshold

The two-hole full law (cde43f7cc05812883bd03c831c6e2355ced2b5ba) extends at its first successful-read rung to every hole width h. In the model with n cyclic coordinates and n named queries, query i omits the h consecutive coordinates beginning at i, returning all others. Assume 1<=h<n, q>=1, and 0<=e<=n-h-q. Put k=q+1>=2.

Exactly k successful queries suffice against e announced erasures iff

    e <= n-hk.

In that regime the exact adaptive attempt count is e+k. Outside that regime it is at least e+k+1; for h>2 there may be more than one activated surcharge. This resolves the first rung, not all higher rungs.

## Proof

Each coordinate is omitted by h consecutive query names. A selection of k=q+1 successful names covers q times iff every h-consecutive interval contains at most one selected name. Equivalently the selected names have all cyclic gaps >=h. Fewer successes cannot suffice because each selected query omits a coordinate. In particular k tight successes are impossible if n<hk.

Otherwise first obtain a successful query, then forbid its h-1 neighboring starts in each direction. The remaining positions are a path of length n-2h+1. To obtain k-1 names spaced by h, scan left to right, consuming one position on an erased read and h positions on a successful read (only the last success needs no trailing guard). Known failures are charged at most once. The path fits these choices whenever

    n-2h+1 >= h(k-2)+1+e,

which is precisely e<=n-hk. This greedy plan is independent of the tuple values. It uses at most e failures.

Conversely let the first query succeed. Erase on demand the first min(e,n-2h+1) positions of its eligible path. Any remaining eligible path has length less than h(k-2)+1 when e>n-hk, so it cannot supply k-1 suitably spaced starts. Names not queried from the adversarial deletion set cannot occur in the successful bank either. The first success is irrevocably a member of any tight k-success solution. After k successful reads other than the erased names have occurred, spend any unused erasures. At least one more successful query is necessary. To force the lower bound e+k in the feasible regime simply spend all erasures at the k-1-success threshold.

## Static tight-cover count and examples

If n>=hk, the number of labeled tight families before erasures is exactly

    (n/k) binom(n-hk+k-1,k-1).

Mark one of k selected starts. There are n choices of its location, then k weakly nonnegative ordered excess gaps summing to n-hk; each unmarked set is counted k times. At zero slack, n=hk, exactly h rigid phases survive.

For h=3 this gives the first activation e=n-3(q+1)+1. E.g. n=12,q=3: zero slack means one erasure forces a fifth success, though a clean cover needs four. For q=1 this matches the uniform circle theorem with n-3 width and n large enough that two reads suffice.

## Replay

Exact boolean minimax for the game of obtaining exactly k spaced successful names, with successful and erased sets retained and every unused name eligible, checked the condition across 317 finite settings n=4..13 (larger n tested k<=3), all feasible erasure budgets when n>=hk. The proof also covers all omitted sizes.

## Archive connections

* Supersingular ternary seams (11c54c76a3858c580c0381de59f26898124fbb7b) show that marked seam spacing matters beyond the scalar count. Here the marked location removes exactly 2(h-1) neighbors, rather than replacing the cycle with a free phase.
* Hereditary forbidden bands for induced Chan--Pak repairs (a1fb4f7b8aeb49d838d6a02c0b8793613183f26a) motivate retaining the forbidden zone around every chosen local object. The current forbidden zone is a literal interval and the path packing gives a sharp bound.
* Pell separated interval-split certificates (eb73520e8fd926e5352cd7624012b5fc77075559) price the span of guarded intervals recursively. Our first-rung geometry has a constant guard h rather than growing Pell guard, so it leads to a linear slack threshold.

The tuple-reduction theorem of Kaczynski transfers this result to one or more silent lies with q=t+1 and degree n-h>=2t+e+1. In the tight regime the exact mixed-fault cost is e+2t+2, otherwise at least one more. No claim about unrestricted higher coverage rungs, Jordan partitions, or prime adjacency is made.
