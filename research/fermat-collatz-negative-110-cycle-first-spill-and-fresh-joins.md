# A two-sided table graph and the first spill from the negative 110 cycle

Use the shortcut T(x)=x/2 on even x and (3x+1)/2 on odd x in the proof. Use unhalved arrows in the table drawing.

## An exact signed table book

Put the common zero at the one-cell table mod 1 and give it one loop. Positive source n has signed page 1−4n; negative source −n has page 4n−1, n>0. The underlying square on either page is multiplication mod M=4n−1, with named integer lifts of row and column. Each signed page is the sole outgoing edge of its source. Its destination is encoded by n/2 if n is even and by 3n+1 or 3n−1 in magnitude if n is odd, respectively. In the odd case read the (3,n) cell (row 3 may reduce to row 0 on mod 3), restore 3n by retaining its quotient as well as remainder, then apply the sign-dependent unit shift. Positive pages −3,−7,−15 carry the known 1→4→2→1 cycle. Negative-side magnitudes 1,2,3,4 map to 2,1,8,2 on pages 3,7,11,15. No uniqueness of positive cycles is asserted.

For different pages, use common named integer coordinates (a,b) wherever both allow the crop, and the common underlying product ab. Each page's quotient level q has staircase boundary ab=qM; the quotient and residue together are exact, while residue-only arithmetic glues canonically modulo gcd(M,N). A CRT-compatible pair of residues can still wrap; use the common lifted product to identify an individual cell. Truncate arbitrary lifted coordinates to finite rectangles for the drawings. In the proof overlay, a join has a single named integer endpoint on both pages. This is a testable marked overlap, separate from identifying congruent cells.

## Arbitrarily long finite ascent before any 111

The actual negative shortcut cycle −5→−7→−10→−5 has word 110. For k≥1 and m>0 with m≡1 (mod 8), put x=8^k m−5. For 0≤i≤k the block endpoints are
`T^(3i)(x)=9^i 8^(k−i)m−5`.
Indeed each starting value is 3 mod 8 inside the first k blocks; applying 110 sends s to (9s+5)/8, or multiplies s+5 by 9/8. The two odd steps inside a block increase and the block endpoints strictly increase. Thus no prefix time at most 3k drops below x, and there is no 111 there. At the apex 9^k m−5, the valuation is exactly two, so the word extends by 00. For j=1,2, the spill value is below x iff
`(2^j 8^k−9^k)m > 5(2^j−1)`.
For positive integral m this gives the sharp cutoff: j=1 for k≤5; first at j=2 for 6≤k≤11; neither for k≥12. For the upper sides compare (9/8)^k with 2 and 4; on the lower sides the integer gaps are >5 and >15 respectively (directly at k=1,2, or by the increasing bounds 8^k(2−(9/8)^5) for k≥2 and 8^k(4−(9/8)^11) for k≥2).

## A fresh smaller join after the apex, before 111

After the first even step the target is z=(9^k m−5)/2, congruent to 2 mod 3. Its alternate odd parent is h=3^(2k−1)m−2; the root's actual parent is even. Thus the final incoming arcs differ. For k=6,…,9, h<x<z, so there is a one-step rival that meets the root before the first height drop (and before 111). Example k=6,m=1: 262139 climbs to apex 531436 then reaches 265718, which is also T(177145). The next halving is the first drop of the root.

For arbitrary k≥6 a longer fresh join exists on an explicit infinite subcylinder of m. Let s=2k−1 and b=2·3^(s−1)−1. Choose a≥s so large that
`2^b (2/3)^a 3^s < 8^k`.
Solve `2^b (3^s m−2)+1 ≡ 0 (mod 3^a)`. The constant 1−2^(b+1) is divisible by 3^s, by the order of 2 modulo 3^s. After division, this fixes one class modulo 3^(a−s) with invertible coefficient 2^b. This class is compatible with m≡1 mod 8. On its sufficiently large positive members let
`y=(2/3)^a (2^b h+1)−1`.
It is a positive integer and y<x by the strict slope inequality. Its first a steps are odd (y+1 is divisible by 2^a), reaching 2^b h; then b halvings reach h, and its final odd step reaches z. This is a fresh join, not an assertion that this is the first possible join in all clocks: it means the incoming edges at z differ. Because T(v)+1≤(3/2)(v+1) for v>0, any rival y<x that reaches z needs at least log_(3/2)((z+1)/x) steps, which grows linearly in k. The long join is therefore not just padding a uniformly short certificate. Nothing here covers every m or every positive seed.

## A bounded, exact ternary replay

At z, any fresh last edge has the odd parent h. Store the inverse frontier in Ferrers rows indexed by rival length, retaining both m=M j+r and current source U j+V with j≥0. Initially (M,r,U,V)=(8,1,8·3^s,3^s−2). Even predecessor doubles U,V. Odd predecessor needs Uj+V≡2 mod 3. If 3|U, keep the entire lane or none. Otherwise solve j≡i mod 3; replacing j by 3j+i refines that lane and gives (3M,r+Mi,2U,(2(Ui+V)−1)/3). For the unrefined odd case use (M,r,2U/3,(2V−1)/3). Check strict order by (U−8^k M)j+V−8^k r+5<0. This passes somewhere iff its slope is negative or the intercept is negative. It is not enough just to count the lanes, or to check the last row while forgetting first hits.

Exhaustive replay through rival length 40: k=9 passes at length 1; k=10,11,12,13,14,15,16 never pass, **for any** m≡1 mod 8 at this named z. At row 40 the lane counts are 57679 for k=10 and 57678 each for k=11,…,16. Each valid inverse word gives one lane. This says nothing about other possible targets in the same ascent. Minimal replay:

```python
for k in range(10,17):
    p, g = 8**k, 3**(2*k-1)
    Q = [(8,1,8*g,g-2)]
    for d in range(1,41):
        assert all(U >= p*M and V >= p*r-5 for M,r,U,V in Q)
        if d == 40:
            assert len(Q) == 57678+(k==10)
            break
        R = []
        for M,r,U,V in Q:
            R.append((M,r,2*U,2*V))
            if U%3:
                i = next(i for i in range(3) if (U*i+V)%3==2)
                R.append((3*M,r+M*i,2*U,(2*(U*i+V)-1)//3))
            elif V%3 == 2:
                R.append((M,r,2*U//3,(2*V-1)//3))
        Q = R
```

## Transfer and limits

The [first-hit staircase card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) separates address from survival. Here block address, first height crossing, and first smaller predecessor are distinct marks. The [guarded ternary card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md) motivates keeping the refined residue, not only a parity or width. The negative branch supplies the positive cylinders' repeating word, not a positive infinite orbit. The [earlier mixed-odd atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ordered-wedge-mixed-odd-collatz-receipt-and-three-route-audit.md) is complementary: it searches a general first-meeting affine menu; this computation requires alternate incoming parity at one marked spill target. The next optimization is to replace the long one-block ternary lamp by a sequence of shorter turns while preserving the same strict order and exact residue.
