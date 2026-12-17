# One-cooling spill: an exact mod-9 fresh-join gate

Let x=2^m u−1 with m≥5 and positive odd u. The initial odd run has exact length m. Suppose there is just one even step immediately after that run, so 3^m u≡3 mod 4. The parity word begins 1^m 01 and its landing after the returning odd shortcut is
```
y = (3^(m+1)u−1)/4 .
```
It is above x, and no earlier point is below x. At this specified y, a fresh reverse arm of length at most m+5 comes from a smaller seed **if and only if 9 divides u**. When it does, the shortest length is m+5 and the source is (8/9)(x+1)−1. When u is not divisible by 9 the result excludes this budget, not longer arms or other landings.

### Two forced reverse steps

In shifted height w=z+1 the inverse maps are O(w)=2w/3 when 3|w and E(w)=2w−1 always. The forward orbit arrived via O in reverse notation, so freshness forces the first inverse E. Applied to y+1=(3^(m+1)u+3)/4 this gives (3^(m+1)u+1)/2, not divisible by 3. Thus a second E is forced. It gives the pure height 3^(m+1)u.

After these forced moves let the remaining word use q odd inverses. Since E(w)≥w and both functions increase on the admissible positive heights, the terminal shifted height is at least (2/3)^q 3^(m+1)u. Relative to x+1 this lower bound is 2(3/2)^(m+1−q). At q=m+2 it is 4/3; at q=m+3 it is 8/9. Therefore within length m+5 any success must use exactly the two forced even inverses and then m+3 odd inverses. This suffix is legal precisely when 3^(m+3) divides 3^(m+1)u, equivalently 9|u. The bound is then attained.

### How the two lifts fit together

The complementary parity class has a second even cooling step. The [second-cooling mixed word](https://github.com/eliottcassidy2000/math/blob/92c53e8f33a6647cce10ebfebfa6343151666d2f/research/collatz-second-cooling-exact-fresh-inverse-length.md) certifies every lift in that class. For the one-cooling class, the additional congruence 9|u accepts one ninth of its lifts, independently of the modulo-4 condition. These two certificates therefore cover **5/9 of each exact initial-run class**, in natural density within that class, with a genuine smaller source and no need for a height drop before the join. This says nothing about what fraction of the remaining lifts may admit other certificates.

The arithmetic gluing is literal. The one-cooling start x and the larger start x'=2x+1 (which has run length m+1 and a second even cooling step) reach the exact same y, by different final edges. The two forced even reverse moves and m+1 odd inverses return to x' from y; two more odd inverses give the smaller source just when 9|u. For x=287 (m=5,u=9), y=1640, x'=575 and the smaller source is 255. The exact second-cooling certificate also links 383 to 287 at 1640. This is a shared landing, not an identification of the distinct first-hit records.

Archive checks: [first-drop/first-join Ferrers frontiers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/first-drop-first-join-ferrers-frontiers.md) separate the two stopping predicates; [short Pell reflections](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pell-short-reflection-relations-and-disjoint-dyadic-banks.md) suggest pricing the forced prefix before counting extra divisibility; [the two-rail table splice](https://github.com/eliottcassidy2000/math/blob/6ea08b352fbc58bff19fb41dc7b2075c5b470c40/research/collatz-two-sided-odd-tables-one-bit-seam-eighth-density.md) retains the side of arrival rather than inferring a join from shared residues.
