# Two mismatched odd types force a lonely shift at every dyadic depth

The [sixteen-shift two-by-two obstruction](https://github.com/eliottcassidy2000/math/blob/e16730328c945fc827ce4095f13f087a198f699c/research/lonely-runner-sixteen-dyadic-shift-packing-census.md) extends to every N=2^h, h≥3. At radius 1/N, choose a base time t₀ at which the speeds divisible by N are safe. On the shifts t₀+j/N assume:
* exactly two other speeds are odd, of unoriented inverse types d₁,d₂ in (Z/N)^×/{±1};
* for every e=1,…,h−2, there are exactly two speeds of 2-adic valuation e;
* there are none of valuation h−1.
Then **d₁≠d₂ guarantees a lonely shift**, regardless of the anchored phase. Equal types admit an abstract maximum-capacity cover, so the type condition is sharp for the independent-phase tiling model. This does not show that equal types at actual phases block all shifts.

## Why all larger pieces can be quotiented out at once

At an odd speed, at most two shifts are bad and, if there are two, they differ by d_i up to sign. At a nonunit of valuation e the bad set is empty or one coset modulo N/2^e, of size 2^e. This follows by reading which grid points lie in the open forbidden arc of length 2/N: for a nonunit the grid spacing is at least the arc length, so at most one distinct point lies in it. Endpoints remain safe.

The total possible size is 4+2Σ_(e=1)^(h−2)2^e=N. If all shifts were blocked, the pieces must be full and disjoint. Every nonunit piece is invariant under the antipodal translation j↦j+N/2 and lies within one parity shore; the two odd pairs each cross parity. Therefore, after the nonunit pieces are removed, exactly one antipodal pair is left on each shore. The two possible perfect matchings between those two antipodal pairs have the same unoriented displacement on both edges of the matching: writing the shores as {x,x+N/2} and {y,y+N/2}, the straight differences are both y−x, and the crossed differences agree modulo N as well. Distinct odd types cannot cover.

Conversely take left pair {0,N/2} and right pair {d,d+N/2}. In either parity shore remove its prescribed antipodal pair. The complement is the disjoint union of one congruence coset of each size 2,4,…,N/4: take the successive sibling cosets along the chain from that pair up to the whole shore. Put one nonunit piece of each size on each shore, then connect the two leftover pairs using two copies of d. This gives the exact converse for abstract translated pieces.

## A family of actual speeds at arbitrary runner count

Take h≥4, any two distinct positive odd speeds whose inverse types differ (for example, 1 and 3), and for each e=1,…,h−2 the two speeds 2^e and 3·2^e. Let A=N−1−2(h−1) and fill with the A distinct speeds N,2N,…,AN. Then there are N−1 moving speeds. At t₀=1/[N(A+1)], the anchor distances are at least 1/(A+1)≥1/N. The preceding argument gives one of the N shifts as a lonely time. Replacing the odd and intermediate speeds by any positive distinct numbers in the same eligible residue types gives unbounded families. More generally the construction accepts any anchored block with a supplied safe time; consecutive multiples are just an unconditional witness at all depths.

This does not certify arbitrary N-runner sets. The archive mechanism is [rooted two-by-two comparison](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) plus the [marked matching split](https://github.com/eliottcassidy2000/math/blob/b359adf6547fcd965f46b17c36a2b999371576e4/research/gilbreath-two-hit-wheel-split-sharp-rainbow-cycle-span.md): a large dyadic complement disappears, but the two crossing edges keep their physical labels. The elementary origin of the anchor method is related to [Allikvere’s modular shifts](https://arxiv.org/html/2609.02604v2#S4), not a proof obtained from the finite census.
