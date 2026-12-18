# A sharp 18-choice window for the incoming square-mark exponent

This follows the [exact ternary inverse phase test](https://github.com/eliottcassidy2000/math/blob/867dc20e7dfeb345cacf4066fa34b0ba13d69dc1/research/heraclitus-collatz-square-mark-exact-ternary-inverse-phases-144-1440.md). Its density alone does not bound gaps. In fact every interval of 18 consecutive positive incoming exponents contains an admissible choice at *any* fixed depth and for *any* fixed farther tail, and 18 is sharp from depth four on. This is a local positive-integer existence result for a fixed even square-mark exponent, with no height cap.

Fix backward tail b₂,…,b_r and even a≥2. In the notation of the exact test, let b₀ be the odd class for which the required t² is zero modulo 3^r. Write b=b₀+2j. The required t² changes to
```
2^(−a) (1−4^(−j))  mod 3^r.
```
Since a is even, its factor 2^(−a) is a square. If j≠0 mod 3^(r−1), put s=v₃(j). Then v₃(1−4^(−j))=s+1 and its leading unit is j/3^s mod3. To see the leading digit, induct on s to get 4^(3^s)=1+3^(s+1) modulo 3^(s+2), and expand the power −j/3^s to first order; the identity for the unit works also for negative j. Hence the entire accepted menu in j is
```
j=0 mod 3^(r−1), or
v₃(j) odd and j/3^v₃(j)=1 mod 3.
```
At depths one, two and three the largest cyclic gaps in b are respectively 2, 6 and 12. For r≥4 the single progression j≡3 mod9 always passes, placing a hit every 18 in b. Between j=3 and j=12 there is no other passing residue: the next possible valuation shell requires divisibility by 27, and zero has a period of at least 27. Thus a window of 17 can miss, and 18 cannot.

## Shared choice: pairs are simple, triples need an extra read

This concerns a common **exponent choice** for separate histories, not a claim that their integer sites coincide. For two menus at equal depth r≥2, a common b exists precisely when their b₀ classes agree modulo 6. Necessity follows because every passing j is 0 mod3, including the zero branch. For r=2 that is already sufficient. For r≥3 and displacement d=(b₀′−b₀)/2 divisible by 3, if d is 0 mod9 then choose j≡3 mod9 and j−d≡3 mod9. Otherwise exactly one of d and −d is 3 mod9, and taking j=d or 0 uses the zero class in one menu and the leading square shell in the other.

The triple test cannot be reduced to pairwise compatibility. For a=2 and r=3, use the tails (4,2), (2,2), (2,1). Their b₀ residues are 3,9,15 mod18, giving menus {3,9}, {9,15}, {15,3}. Each pair has an actual exponent class and the triple has none. To check b₀ directly use 2^(b₀+b₂+b₃)≡−7(2^b₃(2^b₂+3)+9) mod27. The obstruction comes from maintaining the same named incoming exponent, not from a failed single-history square test.

The [144 and 1440 read](https://github.com/eliottcassidy2000/math/blob/867dc20e7dfeb345cacf4066fa34b0ba13d69dc1/research/heraclitus-collatz-square-mark-exact-ternary-inverse-phases-144-1440.md) remains an independent labelling of the marked integer. The three-tail example locates the first incompatibility at mod 27, which neither fixed modulus reads.
