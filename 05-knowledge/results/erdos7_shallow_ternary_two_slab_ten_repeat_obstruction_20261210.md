# Erdős #7: ten repeating cofactors at ternary depth two

December 10, 2026. Combine [the five-label restriction](erdos7_shallow_ternary_five_label_classification_20261210.md) with [the prime-slab survival product](erdos7_shallow_ternary_prime_slab_debt_erdos_20261210.md). A hypothetical finite distinct odd covering system with ternary depth at most two must use **at least ten distinct genuinely repeating 3-free cofactors**. If there are at least six live ternary leaves, the bound is at least eleven. In fact all but at most two live leaves need at least eight extra labels. No bound is placed on depth at 5 or later primes. This is not a disproof of the full conjecture.

## The two privileged leaves

Freeze a live residue mod 9, meaning a residue not covered by a pure 3-power. As before keep one primary per cofactor, and let \(n\) be its number of extras. Let \(a,b\) count the extras of cofactors 5 and 7. By distinctness \(a,b\le2\), and each can reach two on at most one leaf. Use the primary-only distortion measure: the extras must cover mass \(>1463/2000\). For prescribed \(a,b,n\) the prime-slab bound is
\[
 \max_{0\le t\le n-a-b}
 \left[1-(1-a w_5)(1-b w_7)\prod_{p\ge11}(1-m_p(t)w_p)
          +(n-a-b-t)8/147\right].
\]
Here \(m_p(t)\) fills \(t\) prime extras greedily by descending prime weight, at most two per prime, as in the cited slab proof. Composite extras are charged individually. At \(n=7\), the bound is \(<0.725153\) if \(a=0\), and \(<0.731196\) if \(a=1,b\le1\). At \(n=5\) it is \(<0.678718\) if \(a=1,b=2\), and \(<0.708968\) if \(a=2,b=0\). The general bound already excludes \(n\le4\). Thus a leaf with fewer than eight extras must have either \(a=2\) or \(a=1,b=2\); in the latter case it needs at least six. If \(a=2,b=0\) it also needs at least six. It follows that the total saving below eight per live leaf is at most five: three for the one \(a=2\) leaf, and two for one separate \(b=2\) leaf. With \(\nu\) live leaves there are at least \(8\nu-5\) extras. Since each cofactor supplies at most four in total, \(\nu\ge6\) implies at least eleven repeating cofactors.

## With exactly five live leaves, use the valence of two different slabs

Five live leaves require disjoint pure mod-3 and mod-9 deletions. The surviving leaves split across two mod-3 blocks \(A,B\) of sizes three and two. Weight an extra in \(A\) by two and one in \(B\) by three. Every cofactor contributes at most nine to this ledger: a repeated depth-one label can give at most six weighted units, whether in \(A\) or \(B\), and the depth-two label at most three. Every extra can be billed to one of those nonzero original depths (the shallowest active rule is not extra).

Suppose only nine cofactors repeat. They supply at most 81 weighted units. Eight extras per leaf would give 96. By the local classification the only two leaves that can save anything have \(a=2\), or \(a=1,b=2\). Their savings are bounded by three and two and the largest weight at a leaf is three. Thus at least 81 weighted units are required. Equality forces the two distinct exceptional leaves to be exactly the two leaves of \(B\), with five and six extras; all three leaves of \(A\) have eight. In particular the original depth-one rules at both cofactors 5 and 7 lie in \(B\), since each yields two extras on a leaf of \(B\).

Every repeating cofactor must achieve its maximum nine weighted units. Those with their depth-one rule in \(A\) supply exactly \((3,1)\) extras across \((A,B)\); those with depth one in \(B\) supply precisely \((0,3)\). But \(A\) needs 24 extras, requiring at least eight of the nine cofactors in the first category. Cofactors 5 and 7 already take two places in the second category. This is impossible, proving the tenth cofactor is necessary. This argument uses the depth cap separately from the distortion bound, so it does not conflate the measure used within a leaf with the combinatorics of repeated labels across leaves.

## Exact checks

The rational checks use \(w_5=4/15,w_7=10/49,w_p=10/(7p)\) for \(p=11,13,17,19,23\). Enumerating the integer \(t\) in the displayed formula gives the four maxima rounded upward in the text. For example the closest excluded case, \(n=7,a=b=1\), is attained in the relaxation at \(t=2\), and equals
\[
 1-(1-4/15)(1-10/49)(1-20/77)+4\cdot(8/147)
 = 0.731195335276\ldots <1463/2000.
\]
