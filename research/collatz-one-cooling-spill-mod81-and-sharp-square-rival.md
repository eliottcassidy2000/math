# One-cooling spill: two new mod-81 classes and the shortest square arm

Use the positive shortcut Collatz map. Write x=2^m u−1 with odd u, m≥5, and require 3^m u≡3 mod 4, so the named prefix is 1^m 01. At its pre-drop landing y=(3^(m+1)u−1)/4, a fresh reverse arm starts with two forced even inverses in shifted height w=z+1, leaving W=3^(m+1)u. Write X=x+1. The [ordinary-arm mod-9 result](https://github.com/eliottcassidy2000/math/blob/6fc0cb68a38bf8ed997580ada173593aadbd2978/research/collatz-one-cooling-spill-exact-fresh-length-and-nine-gate.md) gives a smaller source at length m+5 exactly when 9|u. That source is always **7 mod 8**, so it cannot be square.

**Ordinary arms.** If 9 does not divide u, put s=v₃(u)∈{0,1} and v=u/3^s. There is no smaller fresh arm through length m+7. At length **m+8** such an arm exists exactly when
```
2^(m+2+s) v ≡ 1 mod 3^(4−s).
```
These are two additional classes of u modulo 81. Together with the ordinary mod-9 class and the [second-cooling half](https://github.com/eliottcassidy2000/math/blob/92c53e8f33a6647cce10ebfebfa6343151666d2f/research/collatz-second-cooling-exact-fresh-inverse-length.md), they bring certified coverage to **46/81 of each exact initial odd-run class**, in natural density within that class.

**Square arms.** On the entire one-cooling spill branch a smaller *square* fresh source is impossible before length **m+8**. At that length it exists precisely when s=3 and
```
u=27v,   (2^(m+6)v−5)/3   is an integer square.
```
This is attained infinitely often for each m≥5, subject to the same dyadic branch. Example: x=721439, m=5, y=4108826, and 755²=570025 enters y by a shortest square arm of length 13. The square is on the rival, not on x+y or on the first drop.

## Proof

After the forced pair, O(w)=2w/3 and E(w)=2w−1. Given b extra even and q odd inverse moves, ignoring legality only weakens a lower bound. The smallest formal output puts all O moves before the E moves: E(O(w))≤O(E(w)), and both maps increase. The resulting shifted lower bound is 2^b(2/3)^q W−(2^b−1). At any fixed total budget, extra E moves only increase the minimal lower bound (or replace E by O in the relaxed word). With one extra E and q≤m+4 the bound is at least (32/27)X−1≥X. Through budget m+8, two or more extra E moves allow at most q=m+4 and give at least (64/27)X−3≥X. With no extra E, any candidate smaller source must have q≥m+3, so needs 9|u and has unshifted residue 7 mod 8. These comparisons use X≥32.

The only remaining word at length m+8 has one extra E and q=m+5 odds. If E is followed by an O it must occur exactly after m+1+s initial O moves: while shifted height is divisible by 3, applying E leaves residue −1 mod 3 and blocks O; the pure odd sequence terminates exactly when that valuation is exhausted. The shifted height after E is 2^(m+2+s)v−1. The remaining 4−s O moves explain the congruence stated above whenever s≤3. When they are legal the final shifted height is (64/81)X−(2/3)^(4−s)<X. If E is last, q=m+5 legal initial O steps require s≥4; this never gives either of the two new ordinary classes, and its unshifted output is 14 mod 16 and not a square. If s=0,1,2 and E is not last, the suffix of at least two O moves gives respectively a source congruent to 7,7,3 mod 8. Only s=3 can therefore give a square, and in this case the one-O suffix gives exactly the displayed source formula.

For infinitude fix m≥5, put B=2^(m+6), and choose an odd root r satisfying 3r²+5≡B·3^m mod 4B. The target square residue after division by 3 is 1 mod 8, which has square roots modulo every power of 2 (by successive lifting). Any sufficiently large positive r in such a progression gives v=(3r²+5)/B>0 with v≡3^m mod 4 and 3∤v; hence 3^m u≡3 mod 4 and s=3. The formula produces the smaller source r². This supplies the square-source test raised in the [Slack proof thread](https://app.slack.com/archives/C0CR5PHT4LR/p1797491275523459).

Archive comparison: [first-hit versus first-join frontiers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/first-drop-first-join-ferrers-frontiers.md) separates a local bound from a global certificate; [primitive Gaussian sheets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-pythagorean-orientations-primitive-crt-sheets.md) suggest using a square residue before setting up a Pell problem; [the signed table splice](https://github.com/eliottcassidy2000/math/blob/6ea08b352fbc58bff19fb41dc7b2075c5b470c40/research/collatz-two-sided-odd-tables-one-bit-seam-eighth-density.md) motivates preserving the incoming edge.
