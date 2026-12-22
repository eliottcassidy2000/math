# Minimum five-cell predecessor join before the first height drop, and a whole initial-run family

Extends [the weighted Ferrers carry and distance-three classification](https://github.com/eliottcassidy2000/math/commit/11186330010f3ade798366533ac191218d7f4701). For the positive shortcut Collatz map, call a word a smaller join if another word with the same elapsed step count and odd count sends a strictly smaller positive integer to the same endpoint. This is a genuine integer meeting certified by the column carry condition; it is not a proof that all starts descend.

## Short-cell cutoff before descent

Let x>=5 be odd, let w be its actual shortcut word of length t<=floor(log₂ x), and assume every nonempty prefix stays >=x. Then no smaller join at Ferrers cell distance at most FOUR exists.

At any prefix with j steps and i odds, every intermediate input is at least x, so 2^j<=(3+1/x)^i. In particular for the elapsed positions j_i of the odd steps,
    2^j_i / 3^i <= (1+1/(3x))^i <= R,
    R=exp(log₂(x)/(3x)) <= exp(log₂5/15) < 1.18.
(The log/x bound is decreasing for x>=5.) A move of an odd position by one contributes at most R/3 in absolute normalized start difference ΔB/3^o, and a move by two contributes at most R. These bounds use the smaller of its two positions and thus also cover movements earlier.

Distance one is impossible by the column lattice. Distance two requires the first odd move right two slots for a smaller partner. That word begins 100, giving a direct drop. Distance three is classified in the earlier note: the latest moved row k>=1 must move by two, preceded by a one-cell move at k−1, and their smaller elapsed positions differ by at least 3^(k-1). But their separation is at most j_k-(k-1) <= k(log₂(3+1/x)-1)+1. For x>=5 and k>=2 this integer bound is smaller than 3^(k-1) (check k=2 then multiply by3 versus linear growth). For k=1 the only allowable separation is one and the smaller join moves both odds right. The initial pattern is 1100 and the actual trajectory drops, a contradiction.

For distance four, a single four-cell slide can join only in first odd row and for a smaller source moves right; this directly drops. The partitions 3+1, 2+2 and 1+1+1+1 cannot be joins: their last changed row has strictly smaller ternary valuation than every other changed row (a 3-cell move has valuation 0, a 2-cell move has valuation1). The remaining partition is 2+1+1. Its latest changed row k must be the two-cell move; one one-cell move must be at k−1 to cancel the leading ternary position; the other at i<k−1. Otherwise the lowest ternary valuation cannot vanish. Let J,I,H be the smaller elapsed positions in these rows. Then
    ΔB/3^o = (ε 2^J + ε' 2^I + ε'' 3^(k-1-i) 2^H)/3^k.
The individual bounds above give absolute value <=5R/3<2. A smaller join requires this positive integer to be exactly 1. The latest move must be positive since the other two together cost at most 2R/3<1. Parity forces H=0: otherwise the numerator is even while 3^k is odd. Thus i=0 and its move is right. We obtain
    2^J ± 2^I = 2·3^(k-1).
Since J>I, its 2-adic valuation is I, so I=1. Therefore k−1<=I=1 and k>=2, hence k=2. The one-cell move at row 1 cannot be left, since its new position I=1 would collide with the first row's right move to position1. Thus both are right, giving J=2 from the equation. The old first three odd positions are 0,1,2 and the last of these must have two following zero slots for the two-cell slide. The original begins 11100, and its endpoint is (27x+19)/32<x for x>=5. Contradiction. This proves the cutoff.

## A family attaining five, and every larger initial odd run

For any r>=1, the word w=1^r 00 has carry B=3^r−2^r. Move its first r−1 odd positions one slot right, and its last odd position two slots right. The new word is w'=0 1^(r−1) 01. The Ferrers distance is r+1, and the carry increase is exactly
    (3^r−2^r−2^(r-1)) + 3·2^(r-1) = 3^r.
Thus for every actual start x with word w, x−1 follows w' and meets it after r+2 steps, by the column lattice test. For r>=4, every nonempty prefix of w strictly increases above x in the sense of no first drop: the coefficient 3^r/2^(r+2)>1 at the end, and its earlier prefixes have even larger margin or only odd increases. In particular r=4 gives the sharp five-cell smaller join 111100 versus 011101, from x and x−1, even while the original six-step trajectory has no height drop. Since x−1 is even, that smaller arm immediately descends further under the shortcut map. This is an exact infinite-family induction certificate.

No small edit proof based only on at most four same-count swaps can certify a smaller join before direct descent at this scale; a five-cell initial-run transfer does. Exhaustive checks of all coefficient-nondropping words through length20 found no distance<=4 smaller join, and the first distance-five example is length6, as the analytic proof predicts.

## A broader density-one receipt argument

For any dyadic shell 2^(t-1)<=x<2^t, the fixed-length parity words identify actual source residues injectively. For each odd count o>=1 and column residue mod3^o retain the word with largest carry B. Every other word admits a larger-B word with the same residue, and the corresponding smaller start x' remains positive since ΔB/3^o<2^(t-o)<=2^(t-1)<=x. Thus except for at most sum_o min(binom(t,o),3^o) shell sites, a smaller genuine join occurs within t shortcut steps; the all-even word directly drops. The sum is O(t 2^(eta t)), eta=0.96538444... characterized by H_2(p)=p log₂3 at p=0.609089767... in (1/2,1). The proof takes the maximum over proportions p: the minimum of the increasing linear exponent and binary entropy has its maximum at that crossing. This is a density-one **smaller-join certificate**, not a universal descent theorem. Classical direct stopping-time arguments are separate; their quantitative rates need not improve under this particular bound.

The two-row Ferrers edits, exact cofactor/column condition, and first-crossing height now distinguish a useful join family from a mere modular return. A hypothetical smallest nonconvergent positive integer must lie among the maximal-carry words and cannot begin a finite 1^r00 block. The unresolved paths require the 01 cooling returns and multi-run cancellations, rather than merely more one-row slides.
