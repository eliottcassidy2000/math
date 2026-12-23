# 203: Sharp smallest three-color cyclic shift carrier, and block inflation

Source [twists.tex](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000203-tanner-codes-constant-rate/tex/twists.tex) and distance.tex reread; earlier full mathematical source read. The source shares binary exponent digits among three minors and needs a long common run of unused digits under several cyclic Frobenius rotations. We isolate the finite coloring problem, not the code construction.

Color Z_m with three colors. For each color k let D_k be the starting positions of monochromatic runs of length ell. The requirement for r rotated copies is: for every named shifts t_1,...,t_r and every color k, there is a position x with x+t_i in D_k for all i. For r=2 this is exactly D_k-D_k=Z_m.

Necessary counting: |D_k|^r >= m^(r-1), by counting (r-1)-tuples of differences from r selected starts. For r=2 the sharper |D_k|(|D_k|-1)>=m-1 comes from nonzero differences. Each of the three colors has at least one run, and on each maximal cyclic monochromatic run the last ell-1 positions are excluded from D_k if the run is long enough; a run shorter than ell has no starts. Since each color must have at least one long run,
sum_k |D_k| <= m-3(ell-1).
Thus m >= 3(ell-1)+3 ceil((1+sqrt(4m-3))/2) for r=2, and at least 3(ell-1)+3 ceil(m^((r-1)/r)) generally.

## Exact first carrier at r=2, ell=1

The smallest m is 15, with partition
C0={0,1,2,3,7},
C1={4,5,8,10,11},
C2={6,9,12,13,14}.
Each difference set is all residues mod15, so all two-shift requirements hold. Counting excludes m<=11. For m=12,13,14 each color must have at least four elements. Exact finite enumeration excludes all three sizes. Reproduction pseudocode:
- enumerate every nonempty mask M on m bits; keep it iff OR of all cyclic translates of M by elements -i for i in M equals the full mask.
- for each retained A containing 0, each retained B disjoint from A, let C be the full mask minus A and B.
- test whether C is retained.
This terminates with no triple for m=12,13,14, and the displayed triple for 15. Verified by exact bit-mask scan (m=9..15). The test is complete because one can rename colors so 0 belongs to A. The displayed triple is directly checkable without enumeration.

## Inflation to arbitrarily long common runs

If an m-cell base coloring meets the r-shift condition for ell=1, inflate each base cell into L=r(ell-1)+1 consecutive cells of that color. For any r shifts on Z_(mL), write each shift as Lq_i+s_i, with 0<=s_i<L. For an offset u within a base cell, the coarse shifts are q_i+floor((u+s_i)/L), which change only at the r residues -s_i modulo L. These cut the offsets into at most r nonempty intervals in the cyclic offset circle. To avoid a wrap interval, translate all shifts by -t_1 first (this leaves the condition invariant by relabeling x), so s_1=0 and one cut is at zero. One interval has length at least ceil(L/r)>=ell, and on it all coarse shifts are constant. The base requirement supplies a coarse x for which all corresponding cells have the specified color. The entire ell-long offset interval then has that color simultaneously under every shift. This proves the inflated carrier works.

In particular explicit period 15(2ell-1) suffices for all pairs of rotations, with no random search at large ell. Not asserted optimal for ell>1. This separates the exact first cyclic carrier from the long-run resource cost. It is an abstract coloring theorem; no claim of stronger Tanner-code distance or rate.

Three archive roots: [paired rotation fence](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-paired-trajectory-all-band-rotation-fence-and-skew-budget.md), [unbased circular orbit recovery](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/carousel-unbased-word-square-recovers-circular-order.md), [Frobenius marked subfield conductor](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-poveda-tournament-stabilizer-all-degree-conductor-a000568.md). Peer carousel rigidity sorting treats primitive rotated words rather than raw counts. Here even the full color histogram is insufficient: difference coverage is the actual named-rotation condition.
