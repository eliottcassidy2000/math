# Four-row physical parity distance: the exact ten-per-period staircase

Extend the [full three-row distance law](https://github.com/eliottcassidy2000/math/blob/365187ec35edd1d2918d198e91d4a6ff2503f850/research/lagrange-gilbreath-three-row-exact-physical-width-distance.md) by one actual row. For even h≥8 and the full even-parity period-h fibre, read every physical cell in the first **four** rows of the length-L lane. Write L=qh+r, 0≤r<h. For q≥1 the exact distance is

    min(L, 10q + g(r)),
    g(0)=−4, g(1)=−2, g(2)=−1, g(h−1)=4,
    g(r)=0 otherwise.

For L=h−1 the distance is 4; for shorter lanes it is zero. In particular on the actual 128-state period-eight fibre, at L=15 the full four-row distance is 14 rather than 11; six lies, or six lies plus one announced erasure, are feasible at that depth. The result gives full-palette feasibility, not the minimum number of queried cells.

## Full-period score

For a nonempty even flip set S let e_i be its circular adjacent transition indicator. The four row scores in one complete period are |S|, wt(e), wt(e_i⊕e_(i+1)), and wt(e_i⊕e_(i+2)). The all-ones set gives distance L exactly. An adjacent pair has one-period score 2+2+4+2=10. A pair at separation two scores 2+4+2+4=12. Any farther pair has adjacent and distance-two cuts of size four each, and at least two nonzero fourth-row entries, so scores at least 12. The latter fourth-row word could vanish only if e were invariant under shift two, which is impossible for transitions of two nonadjacent phases unless h=8 and the four ones of e are equally spaced by two. The transitions of two nonadjacent phases include two adjacent transition positions, ruling that out.

Every proper even set of size at least four also scores at least 12. Use the three-row cycle bound cut_1+cut_2≥6; for size at least six this already suffices. For size four, any cut sum at least eight suffices. If the sum is six, either the adjacent cut is two and S is a single interval of size four, or the adjacent cut is four and the distance-two cut is two, or the adjacent cut is six and the distance-two cut is zero. The last case would make e constant, impossible at h≥8. With adjacent cut four and distance-two cut two, e has a single run of four ones. Then the original word is constant outside that run and differs from that constant at just two alternating sites; S has size 2 or h−2, not 4 at h≥8. In the interval case the two transition positions are four apart on one side and at least four apart on the other, and the fourth row has four nonzero entries. This leaves adjacent pairs as the only proper even sets scoring below 12.

## Prefix and wrap corrections

At r=0 the physical bank deletes 1,2,3 wrap checks from rows 1,2,3 (rows numbered from zero), so a proper nonadjacent pair or larger set still scores at least 12q−6≥10q−4. For an adjacent pair {i,i+1}, test these six wrap checks: the only negative bonuses are −4 at i=0,h−2, −2 at i=1,h−3,h−1 and −1 at i=2,h−4, giving the exact lower bound and witnesses.

At r=1 the physical bank adds singleton 0 and removes three wrap checks. The uniform-12 sets still exceed 10q−2. On adjacent pairs the bottom bonus is −2, attained at i=1,h−2; the only other negatives are −1 at i=2,h−3. At r=2 just one wrap check is missing and the pair {2,3} avoids the extras and crosses that check. For 3≤r≤h−2 all physical extras lie in the prefix 0,…,r−1, so the pair {r,r+1} attains the uniform score.

At r=h−1 the bonus consists of the four rows on the prefix of h−1 phases. If both elements of an adjacent pair are visible, the prefix adds at least two singletons, one path cut and two distance-two cuts. If one is the unseen phase, the other is an endpoint of the prefix, yielding exactly one of each kind of report (four total). For a uniform-12 set, at least two bonus singleton reads suffice since q≥1, except for a pair with one phase invisible; in that case at least one of the path edges also detects the visible phase. Hence the minimum proper-set score is 10q+4. Finally, for L=h−1 any set with at least four flips gets four visible singleton reports or three plus one path cut. A pair with both phases visible gets two singletons and at least one edge of each span (it cannot be a whole parity path). A singleton visible phase from a pair across the seam of visibility gets at least one report of each of the four types. This proves the short-lane value four; below h−1 two invisible phases always give distance zero.

For an independent finite check, directly taking cyclic parity differences for every nonzero even flip set at h=8,10,12,14,16, at lengths from h−1 through 3h, matches the formula. This concerns finite parity recovery, not integer heights or the leading Gilbreath wall.
