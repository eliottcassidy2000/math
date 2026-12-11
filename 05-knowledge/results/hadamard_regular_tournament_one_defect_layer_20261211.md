# Exact first defect layer of the marked regular-tournament metagraph

In the [circular stability law](https://github.com/eliottcassidy2000/math/commit/377b9cffa4903e67bd672c128e029405e41f8264), the defect E is backward arcs above the consecutive-step clock minimum, with the linear order held fixed.

**Comparison.** For n=2r+1, one-winding discrepancy cycles are in bijection with nonempty subsets U of a fixed n-cycle whose maximum gap is at most r. The polynomial for their arc-edit distances from the clock is

    (1+x)^n - 1 - n x(1+x)^r.

The coefficient at x^k is binom(n,k)-n binom(r,k-1) for k>=1. In particular the one-winding slice has 2^n-1-n2^r members.

**Why the layers differ.** A discrepancy set in the reference clock is Eulerian. Decompose it into directed simple cycles. Each carries positive integer defect. So E=1 means the discrepancies form just one directed cycle with total positive clockwise length L. If the cycle has k arcs and winds w times, then E=k-2w. Merely setting E=1 does NOT force w=1. It forces k=2w+1. To get the exact first shell, it is therefore essential to distinguish unit winding from unit defect.

The formula above applies to the *one-winding regular repair layer*, irrespective of its defect. For a one-winding cycle, the vertices must be visited in their cyclic order, and the gap test is necessary and sufficient. A nonempty subset fails the gap test iff some gap is at least r+1. This gap is unique (two would exceed n); its starting vertex can be chosen in n ways. For k>=2, summing the choices for k-2 remaining interior vertices over gap lengths r+1 through n-1 gives binom(r,k-1) by hockey stick. The singleton case agrees separately. A k-vertex tour in this slice has defect k-2.

## Exact unit defect instead: a sum of positive odd steps

Use the deficit steps a_i=n-2l_i, where l_i is the length of the i-th reversed arc. These are odd numbers in [1,n-2]. Unit defect is exactly sum_i a_i=n. Consequently the partial sums of a_i before closing are all distinct mod n. Multiplication by -2 identifies the original clockwise clock walk with this walk by a_i, so the discrepancy cycle is automatically simple. Conversely, every such positive composition produces a discrepancy cycle after multiplication of the addresses by (-2)^(-1) mod n. The one-part composition (n) is excluded because it gives a loop; all other positive odd parts in a composition of n are automatically <=n-2.

Thus the precise classification has two complementary readings: in the original clock use *unit defect*, and in the transformed clock use *unit winding with odd gaps*. Each based composition of n into k odd parts gives n starting addresses; each resulting cycle is described exactly k times. The number of unit-defect tournaments at distance k is therefore

    (n/k) binom((n+k-2)/2, k-1),    k=3,5,...,n,

and zero otherwise. In particular n=5 gives five triangle reversals and one longest-layer five-cycle, not eleven. This distinction is why a raw gap condition in the untransformed ruler is insufficient. At n=7 the three distances 3,5,7 contain 14,7,1 witnesses.

## A Fibonacci count without naming a start

In the transformed clock the selected sites have only odd gaps. Thus the unselected runs have even length and tile uniquely by neighboring dominoes (the selected set is nonempty since n is odd). Selected sites are monomers; the only forbidden tilings are the n choices with a single monomer. The number of circular monomer-domino tilings of n labeled sites is the Lucas number L_n: split by whether the seam between labels n-1 and 0 is crossed by a domino, giving F_(n+1)+F_(n-1). Thus the unit defect layer has exactly L_n-n members. The repaired clock is an explicit compress-and-expand dictionary between binary matching configurations and regular tournaments, rather than a numerical Fibonacci analogy.
