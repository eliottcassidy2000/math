# The 3,714-gap readout survives beyond 1,496 lies if the span grows

The [exact span-equals-lies frontier](heraclitus-gilbreath-3714-global-overlap-private-fringe-through-1496.md) stops when the left endpoint's read neighborhood hits the anchor. This is an obstruction to that particular span choice, not to larger read banks. Beyond it, the exact feasibility frontier follows from two-edge paths, without assuming isolated marked gaps. There is also an exact read count once the total number of endpoints is the main constraint.

Index unknown prefix bits by 1 through N, and the fixed anchor by 0. Let the rightmost of the 16 selected gaps in the width-3,714 certificate end at B=3714, and the leftmost begin at A=1497. The target is their XOR plus a known constant. Allow every endpoint parity and every interval parity of span at most s, each once. A read of the interval from the anchor to an endpoint is not a new measurement in addition to the corresponding endpoint parity. Write q=2h+1 for correction of h lies.

## Exact span and lookahead for h≥1497

A fixed bank exists, and hence an adaptive bank exists, precisely if
```
s >= 2h − 1496,
N >= max(3714, 2h+1, 3714+2h−s).
```
The span inequality comes from the singleton cut at A, which has degree at most A+s. The N≥2h+1 inequality is the total-degree ceiling. At the final selected endpoint B the singleton degree is at most s+N−B+1, which gives the remaining condition. If any condition fails, two source assignments differing on a single marked endpoint have complete read words at distance at most 2h. One common transcript agrees within h lies with each, even if the strategy adapts.

For sufficiency, take one selected gap with endpoints a,b=a+1. Available pairwise edge-disjoint parity paths are its direct read, the two-spoke path through 0, and two-edge paths through every common ordinary neighbor. The total number of paths is exactly the length of the clipped interval [max(1,b−s),min(N,a+s)]: subtract the two marked vertices and then add back the direct and fixed-anchor paths. This length is
```
min(2s, a+s, N−b+s+1, N).
```
Every term is at least q under the displayed conditions (for the first use h≥1497). The path majorities recover all selected gaps. Paths may share reads *between* different gap decoders; this does not affect the conclusion because the bound of h errors holds for each gap's own edge-disjoint bank. Taking the union gives a valid fixed bank.

Thus at 1,497 lies the least span is 1,498, with 1,496 extra endpoints needed at that span. The maximum supported h need not stop at 1,496 at increased span.

## Exact read count in the endpoint-limited regime

For h≥2605, the two coordinatewise minimum values can be attained simultaneously: s=q−1497 and N=q. Every marked terminal is now adjacent to all other vertices, including the root. Indeed the longest required marked incidence has length max(3713,q−1497)=s. The extent N=q forces *all* these incidences by the singleton cuts. Their union has exactly
```
32(2h+1) − 496
```
reads. It already corrects h lies. To see this, let a target-changing cut contain j terminals on its smaller terminal side, so 1≤j≤16 and j is odd. The j(32−j) terminal edges cross. Each of the N+1−32 ordinary vertices, including the root, contributes at least j crossing incidences whichever side it belongs to. Altogether the cut has size at least j(N+1−j)≥N=q, with equality on a singleton marked terminal. This proves exactness. At h=2605 the optimal coordinates are span 3714 and 1497 extra endpoints, and the fixed bank has 166,256 reads.

These are solely robust readouts of the normalized binary apex. They neither enlarge the bounded-append certificate nor concern additional reads of the original prime-2 wall.
