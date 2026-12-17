# The first pre-drop raw square appears at shortcut four

Use the shortcut Collatz map on positive seeds n>1. A raw square at step j means n+T^j(n)=q². A pre-drop landing has no earlier or current iterate below n. This mark is not a square rival.

**The first possible step is exactly four**, also under the additional restriction that the prefix contains no 111. The entire set of earliest certificates is:
```
parity 1101: n=(16q²−23)/43, q>0, q≡±17 (mod 43);
parity 1111: n=(16q²−65)/97, q>0, q≡±17 (mod 97).
```
Thus q=17 works twice: seeds 107 and 47 have distinct landings 182 and 242, respectively. More generally the two branches can share the same square precisely when q belongs to the four CRT classes given by choosing each sign independently. They then do not share the landing. Only the 1101 branch is eligible under no-111.

**Proof.** The first pre-drop step must be odd. An odd step followed by a halving gives (3n+1)/4<n for n>1, so the first two steps must be 11 whenever two pre-drop steps exist. The complete list of possible pre-drop prefixes up to length four leads to these identities and vetoes:
```
1:    2q²=5n+1     -> q²=3 mod 5
11:   (2q)²=13n+5  -> 5 nonsquare mod 13
110:  8q²=17n+5    -> q²=7 mod 17
111:  8q²=35n+19   -> q²=3 mod 5
1100: (9n+5)/16<n -> already dropped
1110: (4q)²=43n+19 -> 19 nonsquare mod 43
1101: (4q)²=43n+23 -> q≡±17 mod 43
1111: (4q)²=97n+65 -> q≡±17 mod 97
```
Reducing the reconstructed seeds mod 16 gives 11 on the first branch and 15 on the second, exactly the required parity cylinders. For the admissible seeds the four affine landing heights have not dropped. The first-step veto applies to *every* odd seed, independently of the incoming reverse word: on a depth-64 no-111 survivor, a first-step square-rival repair cannot share a raw-square chord with that landing, even if the repair is lengthened. This generalizes the two mod-5 instances in [Hadamard's conditional repairs](https://github.com/eliottcassidy2000/math/blob/33335ed9fce05831ff877b5d274d8e83053b61c8/research/collatz-new-ternary-phase-square-repair-length-twelve.md). A joint search that requires a pre-drop raw chord should start its forward landing bank at step four, not merely increase the inverse budget at steps one through three.
