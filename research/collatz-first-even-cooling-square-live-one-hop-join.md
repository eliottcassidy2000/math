# The first live square during even cooling gives a one-hop Collatz join

The [third-cooling square](https://github.com/eliottcassidy2000/math/blob/1879b7075c18679141eacf634d87860b56ae0e6f/research/collatz-shifted-square-third-cooling-live-square-dead-join.md) can hit the raw-square mark but has no fresh incoming edge. For the second cooling landing there is an exact parametrization with an actual smaller fresh predecessor, and the earlier square marks can all be excluded.

Use the positive shortcut, and put
```
z ≡ 50 or 95 (mod 145),  z>0,
n = (64z²−65)/145,
y = (81n+65)/64,
m = (2y−1)/3 = (27n+11)/32.
```
Then n is positive, and the shortcut history to its first raw square sum n+y=z² has parity word 111100. It first meets the trajectory of the smaller positive odd m at y, through the single fresh incoming edge m→y. No earlier landing of n equals m, because all are ≥n. This join occurs strictly before the first drop. The first drop is at shortcut 7 when z is odd, and at shortcut 8 when z is even.

The least positive instance is
```
1103 → 1655 → 2483 → 3725 → 5588 → 2794 → 1397,
931 → 1397,     1103+1397=50²,
1397 → 2096 → 1048 < 1103.
```
For odd z the least instance is n=3983, y=5042, m=3361, z=95, with first drop to 2521. This is a square-marked constructive pre-drop join for an infinite family, not a statement that every seed has one.

## Exactness and minimality in this cooling model

The landing after four odds and two evens is y=(81n+65)/64. The raw square equation is exactly 145n+65=64z². Modulo 5 its only root is zero; modulo 29 its roots are ±8, giving exactly the two stated classes. Any such integer n is 15 mod 64 by this equation. That implies all four odd steps, then two even ones. Conversely, the same equation forces one of the two root classes on any 111100 path with the square mark. Since y≡2 mod 3 the fresh odd predecessor exists; the original predecessor is 2y, and m<n for n≥3. Both cooling points are still above n.

At the first two odd landings the raw sums are respectively 6 and 2 mod 8. At the third the raw sum is (35n+19)/8≡3 mod 5. At the fourth it is n+4y, either 7 or 3 mod 8. A square w² at the first cooling point would give 145w²=226z²+65. Write z=5t and divide by 5: 29w²=1130t²+13, impossible mod 5. Thus shortcut 6 is the *first* square mark, not merely a chosen square.

For odd z, y=z²−n≡2 mod 8 and y/2<n. For even z, y≡1 mod 4, so the next odd shortcut is followed by a halving, reaching (243n+259)/256<n for n≥20; intermediate heights are still above n. This proves the stated drop addresses for all parametrized seeds.

No earlier even cooling address can furnish such a join after an initial all-odd run: the earliest even cooling index is two, and for at most three initial odds that landing is already below the seed. For example the three-odds case is (27n+19)/32<n for n≥7, and the one- and two-odds cases follow from (3n+1)/8 and (9n+5)/16. Odd cooling indices after an all-odd run are 1 mod 3 and have no fresh odd predecessor, as in the linked third-cooling result.

The entire construction is by quadratic progressions, with no assertion for a prescribed seed. It distinguishes a live square certificate from both a dead fresh edge and a later unmarked merge.
