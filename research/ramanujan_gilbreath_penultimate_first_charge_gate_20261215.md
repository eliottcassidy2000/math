# A sharp first-charge gate for the Gilbreath penultimate rail

Start from the [three-rail atlas card](https://github.com/eliottcassidy2000/abstract-structures/commit/c72d5520474adccb60feceb925c2b72888b9b291) and its [exact paired-cone classifier](https://github.com/eliottcassidy2000/math/blob/89fe995b3b4acdfd7e367f444f37f2de4468a05a/research/gilbreath_three_rail_exact_prequadratic_screen.md). This is a cheap **exclusion** test, not a substitute for that classifier, in its pinned-wall, prequadratic band (K=k+1, r=k+E<\binom{k}{2}), odd (k\ge11), even (E\ge2), and penultimate-zero flag (c=1).

Let (a,b,c,d) be the four exterior zero flags as in the classifier. Write (F_A=2^k-A/2, F_B=2^k-B/2) for the actual half-defects of the neighboring parent heights. A positive penultimate subtraction at its first column (j) requires
```
j >= 3,
F_A - (a + k*b + 1) >= 2^(j-1) - 2,
F_B - (b + k + d)   >= (K-j)*(2^(j-1) - 2).
```
In particular a positive penultimate subtraction is impossible if either excess is below (2) or (2(k-2)), respectively. If (F_B=r), the second test is simply (E<b+d+2(k-2)). The increasing cost also cuts the column list before any rail state search. Zero-charge subtractions have no effect and are deliberately not excluded.

**Proof.** At the first positive subtraction on the penultimate rail its half-defect is still 1 immediately before the move. Its left input is maximal: the paired-cone localization excludes interior positive charges, and no exterior rail contributes to that input. Thus its right input is (2^{j-1}-2); at (j=2) this is zero. This single charge has Pascal weights 1 in A and (K-j) in B, and other charges cannot cancel it. In the localized range (K-j\ge4) the weighted bound strictly increases: the difference from (j) to (j+1) is ((K-j-2)2^{j-1}+2). This proves every inequality.

**Sharp in the model.** Take a penultimate minus at column 3 and every other move plus, with leaves prescribed by the four flags. This is legal and attains both bounds exactly: (F_A=a+kb+3, F_B=b+k+d+2(k-2)). For the prescribed colors (b=d) this is an even value of (E), in the band for all the stated (k); (F_A\le F_B). So no larger threshold based solely on these two excesses can exclude every positive subtraction. This witness says a subtraction can occur, not that it must occur; the exact state classifier is needed for the latter. The source's (k=11,E=20,b=d=1) witness requiring this rail is exactly on the B threshold.

**Actual half-gap screen.** For an anchored verified wall with adjacent height samples (A,B) given, the four flags can be read without reconstructing sign history. The first off-wall column has entries 0 or 2. In divided-by-two units its (i)-th entry modulo 2 is the (i)-fold forward difference of the top half-gaps starting at the first off-wall position, evaluated modulo 2. Absolute value equals signed difference in this field. Thus each of the four flag queries (rows (0,1,k,k+1)) is one XOR of addresses indexed by submasks of (i), and the flag is 1 minus that bit. Compare the two excesses above. This tests a candidate in an already pinned wall, does not certify the wall from half-gap parity, and does not claim sharpness on consecutive primes.

Structurally this is a marked two-owner cost test: retain the vector of Pascal valuations, not just its entry for B. Like the [Cayley–Delannoy marked path weights](https://github.com/eliottcassidy2000/math/blob/f87e90820a423c737921d0c9b6790ee3e741759e/03-artifacts/drafts/cayley-delannoy-tournaments.tex), the same move has different multiplicity when viewed from the two endpoints.
