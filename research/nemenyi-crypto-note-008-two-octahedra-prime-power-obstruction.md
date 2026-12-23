# Pollock: only 5 and 7 can occur in odd prime powers that are sums of two octahedral numbers

Circular pass 50, directory 000008 (manifest only; cryptographic methods excluded). Standalone global positive-number arithmetic, contrasting the [two-octahedron local coverage theorem](https://github.com/eliottcassidy2000/math/blob/main/research/euclid-crypto040-pollock-two-octahedral-local-counts.md) with the [same-center tetrahedral-pair obstruction](https://github.com/eliottcassidy2000/math/commit/547ff5e199adfeb9b5de2bdb88e03e2b223bee32).

Write O(x)=(2x³+x)/3 for x≥1. For every odd prime p, if p^k=O(x)+O(y), then p=5 or 7. More precisely the complete remaining tests are:
- p=5: k=3j−1, j≥1, and 3d²+2=5^(2j−1), s=5^j.
- p=7: k=3j+1, j≥0, and 3d²+2=5·7^(2j), s=3·7^j.
Here d must be a positive integer; x,y=(s±d)/2. These tests are both necessary and sufficient, since any such d is odd by reduction mod8 and 0<d<s by the equations. Not claiming to solve the two remaining exponential square tests.

Proof: put s=x+y and d=|x−y|. The exact factorization is O(x)+O(y)=s(s²+3d²+2)/6. Since O(x)≡x mod2, s odd, s≥3, d odd and d≤s−2. Therefore
   s³/6 < p^k < 2s³/3.
The upper inequality follows from d≤s−2 and s≥3. Also s divides 6p^k. For p=3, s=3^j, j≥1, so 3^(k−3j) is between 1/6 and 2/3, forcing k=3j−1. The equation then gives 3d²=3^(2j)−2, impossible mod3.

For p≥5, either s=p^j (j≥1) or s=3p^j (j≥0). In the first case p^(k−3j) is in (1/6,2/3); only p=5 and exponent −1 fit. Substitute to obtain the first stated square condition. In the second p^(k−3j) belongs to (9/2,18). Thus exponent=1 and p∈{5,7,11,13,17}. Substitution gives 3d²=(2p−9)p^(2j)−2. Mod3 requires p≡1 mod3, leaving 7,13. At p=13 the right side is 17·13^(2j)−2≡7 mod8, incompatible with the left side 3 mod8. p=7 gives the second condition. QED.

In particular the ONLY odd prime obtainable is 7=O(1)+O(2). There is also 5²=O(2)+O(3), and 7⁴=O(6)+O(15). No p³ for any odd prime p, and no odd prime≥11 at any power. The two-octahedral modular addition result can hold at every modulus while all these prime-power families are individually excluded by *positive* combined index height.

Replay: all 125,250 ordered-by-size positive index pairs x≤y≤500 tested against prime powers for odd primes through 97. Only the three examples above appeared. This is a partial Pollock obstruction, not the seven-term Pollock theorem.

Three archival roots: [operation triangle and Fermat returns](https://github.com/eliottcassidy2000/math/commit/182a65029eadd6f17aa5e4e1dba213660fc5200e), [Berggren inherited twisted edge](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-twist-rational-inherited-edge-finiteness.md), [marked three-square Pell sieve](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-three-square-local-sieve-then-marked-pell-phase.md). The divisor s is the retained seam rather than a pooled modular count: the two surviving bases match the 5/7 tests but their exponent families are different.
