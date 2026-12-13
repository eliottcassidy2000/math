# One varying prime realizes any rational weight table with tied erased switches

2026-12-13. The [independent-switch rational construction](https://github.com/eliottcassidy2000/math/commit/47bfe0d846d4328a681200939c8018fdc660a844)
uses many target primes. Here a single target prime suffices, at the
price of tying several physical midpoint switches to one logical bit.
These are exact singular-series weights of specified offset patterns,
not actual frequencies or prime-tuple realizations.

Clear denominators of the desired positive rational weights.
Let the resulting integers be W(x), on x in {0,1}^m.
Put b=min W and L=sum_x(W(x)-b). If L=0 the result is immediate.
Choose an odd prime q with q>=2L+b+1. Use L distinct nonzero pairs
{r,-r} of residue classes, one pair for each requested unit bonus.
Assign W(y)-b such bonus pairs to assignment y. Choose b more
unused classes as a permanently missing set.

A group assigned to y contains one physical midpoint box for each
logical bit, wired to that bit. As in the independent construction,
its five labels are

    B, B+M, B+M+A or B+3M-A, B+3M, B+4M,

with B,M,A even and 0<A<M. For the group associated with r, take
B=M=0 mod q and choose A=±r mod q so the physical movable label is
-r whenever the corresponding bit equals the bit of y, and +r
otherwise. Place fixed labels at -r and at every residue outside
the variable +r classes and the b reserved holes. This is done with
distinct even offsets outside the boxes, by taking suitable lifts.

The group residue +r is missing exactly on assignment y. All other
misses are the b reserved holes. Thus q−nu_q(x)=W(x) exactly.
The union of the whole family misses the b reserved classes,
independently of which physical boxes are tied. Each box, even with
its bit untied, has the same entire first difference row; its two
outer gaps are both M, so disjoint boxes do not interact at their
boundaries. The family with tied switches therefore also shares that row.

Finally let D be the undilated span. Dilate by all primes <=D other
than q. The q counts are unchanged up to relabeling, every other
prime <=D sees one class, and primes>D that are not q have the
same count on every setting because the undilated offsets were
distinct modulo those primes. All settings contain the same number
of labels, so their full singular-series weights are proportional
to W(x), with exactly one varying prime.

## Tradeoff and a sparse version

More generally if W(x)=b+sum_j c_j [x|S_j=y_j], with positive integer
c_j, the construction uses L=sum_j c_j residue pairs and c_j copies
of the group for S_j only. Thus small positive subcube decompositions
give small box banks even if the full table is large.

Tying is essential to the claim as stated. If a logical flip changes
just one physical label, its flip changes q−nu_q by at most one.
More generally with r_i copies of bit i the change is at most r_i.
So arbitrary ratios at a single prime cannot in general be obtained
with one moved label per bit. This observation does not constrain the
many-prime construction or say the one-prime copy bound is optimal.
The gap cap grows under dilation.
