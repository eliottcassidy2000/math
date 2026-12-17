# Exact ternary target distance for arbitrary prime banks: split by parity first

Extend [the sharp ternary cutoffs](https://github.com/eliottcassidy2000/math/blob/9a23bb7f159b87d6cbd3b3475b56eb103c5a8403/research/ramanujan-collatz-ternary-address-next-three-sharp-prime-cutoffs.md) and [signed CRT verification](https://github.com/eliottcassidy2000/math/blob/861950568093067476c0f300e76526759386b673/research/collatz-pell-mixed-reports-signed-crt-consistency.md). Work on the lane e≡1 mod 3, and decode e mod 3^a for a≥2 from a finite bank of square reports. At prime i, equality of two reports occurs exactly when e−f≡0 mod L_i or, if available, e+f≡c_i mod L_i. The result concerns this address model, not actual Collatz tapes.

Let H contain the strong clocks (3^a|L_i), and W_even the remaining clocks of even length. For parity η=0,1 define
```
R_0 = H,           R_1 = H ∪ W_even.
```
From R_η retain only rows with a reflection center individually consistent with S≡2 mod 3 and S≡η mod 2. Join two retained rows when their centers agree modulo gcd(L_i,L_j). Let C_η be the maximum clique size (zero on the empty graph). **The exact minimum Hamming distance between reports with different targets is**
```
min(|R_0|−C_0, |R_1|−C_1).
```
Consequently the bank corrects t errors and b erasures exactly when this number is at least 2t+b+1. The odd branch can charge weak even clocks, which a strong-only center-clash test does not see. The same proof gives weighted distance if row costs measure distance: replace cardinalities and maximum clique sizes by total weights.

Proof: write Δ=f−e and S=e+f. They have the same parity η; S≡2 mod 3. On every row in R_η, direct agreement is impossible, by the target difference or by odd parity. Any agreements there must satisfy their reflection congruences with the same S, so they form a clique. This gives the lower bound in each parity, whether or not weak rows outside R_η happen to agree.

For attainability, choose Δ divisible by every period outside R_η with v_3(Δ)=a−1. This is possible: all their 3-parts are weaker than a, and if η=1 their periods are odd; if η=0 add a factor 2 if needed. Choose S via generalized CRT for the maximum clique and the two lane congruences. Then (S−Δ)/2 and (S+Δ)/2 are integers in the required lane with distinct targets and exactly the claimed distance. One may shift S by a sufficiently large common multiple without changing any reports so the exponents are positive. For a fixed distinct set of report slots, the Hamming threshold gives the stated noisy-decoding criterion; no independence assumption on the numerical data is used.

For three strong lane-injective rows the formula immediately gives distance at least three, as in the recent winning banks. At a cutoff with one reflective row and two injective strong rows, the even branch witnesses distance two whenever that reflection is individually allowed. More generally a clique must keep the **same** S at every prime, even if one can arrange pairwise coincidences using separate values of Δ.

Archive lenses: [signed two-coset holonomy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/two-coset-overlaps-signed-crt-holonomy.md) keeps a shared address, [the resolvent fault budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-divisor-resolvent-bank-digit-redundancy.md) gives the mixed Hamming criterion, and [the circular gap test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/repeated-modular-block-largest-circular-gap.md) separates local masks from their coherent CRT realization.

## A weak even clock can really help

For a=2 the two actual bank primes 7 and 8209 have (L,c)=(4,2) and (2052,413), by the Pell recurrence initialized at (7,2) with update (49x+120y,20x+49y) mod p; stop at its return and test the center (7,−2). The strong row 8209 alone is ambiguous: e=205,f=208 have sum 413 and distinct mod-9 targets. Adding the weak 7 row makes the bank injective on the mod-9 target. On the even branch 8209 cannot reflect (its center is odd). On the odd branch 7 cannot reflect (its center is even), and cannot agree directly (its period is even). Hence the joint distance is one although 7 has no 3-adic digit. The even pair (1,13) attains distance one by direct agreement at 7. This is a small explicit setting where weak clocks help, not just an extra case in an abstract formula.
