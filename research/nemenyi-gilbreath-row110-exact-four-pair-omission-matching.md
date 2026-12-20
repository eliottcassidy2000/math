# The actual row-110 seed has exactly four forbidden omission pairs at wheel 47

In the 262,144-gap consecutive-prime fixture, keep the half-gap bands, all odd prime tests through 47, and the start 3. For any predetermined omission set R, reveal the true exact raw values on its complement. The target is the **whole exact integer row 110** on the observed tape, not worst-case identification for every possible query reply. A remaining compatible alternative need not be a consecutive-prime tape.

The revealed values certify that row if and only if R contains **none** of these four zero-based pairs:

    (149678,149680), (149685,149687),
    (202315,202317), (224658,224659).

Thus the read-failure hypergraph on the actual replies is precisely a matching after taking inclusion-minimal supports. There is no hidden triple or longer minimal support at this wheel and target.

## Extract the minimal supports, not the union of all discrepancies

The [exact integer decision diagram](https://github.com/eliottcassidy2000/math/blob/f8f3c1066bbe2337204cf8c2d4a10cd76f02eba9/research/nemenyi-gilbreath-row110-exact-wheel-query-frontier.md) reduces the target to four independent live sections. A high-choice bitmask in a section has the following values in display order:

| First coordinate | Allowed masks | Actual mask |
|---:|---|---:|
| 149678 | 4,2,1 | 1 |
| 149685 | 4,2,1 | 4 |
| 202315 | 6,5,3 | 3 |
| 224658 | 2,1 | 1 |

The first pair of sections has output matrix ABC / BBB / BBD. Its actual output is B. Output A is attained by changing just the first section from 1 to 4. Output D is attained by changing just the second from 4 to 1. Output C contains both changes and so no new minimal support. The third section has output classes ABB, so the mismatch is exactly 3→6. The fourth section has classes AB, so the mismatch is 1→2. In each case the changed named coordinates come from XOR with the observed mask. The four individual witnesses extend to full legal tapes because each section has a singleton entrance and exit, and the other sections can stay at their observed choices. Conversely every bad tape changes at least one of these output classes. Changes outside the four active sections cannot affect the target.

Replaying the diagram gives the same 37 variable cells and all 54 combinations of the four active variables. Of the 54, exactly 12 yield the actual row and 42 do not; extracting inclusion-minimal supports from those 42 yields exactly the four pairs above. No need to enumerate the enormous number of inactive-section configurations.

For exactly r uniform omissions from N=262144 physical positions, failure of certification is exactly

    Σ_{j=1}^4 (−1)^(j+1) C(4,j) (r)_(2j)/(N)_(2j).

At r=512 it is about 0.000015228959 (roughly fifteen in a million), not the perfect-matching estimate for a matching covering the whole population. The universal finite edit envelope is attained by this measured *four-pair* obstruction family relative to no constraints. Earlier leading-wall safety still follows from the original decision diagram. No infinite Gilbreath renewal or prime adjacency assertion follows.
