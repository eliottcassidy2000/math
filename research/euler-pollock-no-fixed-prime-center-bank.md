# No fixed finite prime bank repairs this Pollock family

The earlier [power-of-two obstruction](euler-pollock-fixed-smooth-center-bank-obstruction.md) assumed the bank omitted 137. Once the original center can vary, that exception disappears. In fact **every** finite set S of allowed prime divisors of the replacement center fails, on a positive-density progression of original centers, for both the tetrahedral and octahedral laws simultaneously.

For the 24a−48 excluded shell the two scaled targets are
```
H_T(a) = 4a(28a²−18a+35),
H_O(a) = 8a(56a²−36a+73).
```
Write F_T and F_O for the two bracketed polynomials. A replacement center b must divide the corresponding H. Choose a≡5 mod 18. Then a is odd, coprime to 3, both F's are odd, and v_3(F_T)=v_3(F_O)=1: at a≡5 mod 9 the bracket values are respectively 6 and 6 mod 9 (both computed directly).

For each p≥7 in S, choose a nonzero residue of a at which neither quadratic vanishes. There are at most four excluded residues among p−1, so a choice always exists; neither polynomial is identically zero. At p=5, if needed, take a≡3, where the bracket values are 3 and 4 mod 5. These choices are independent and the CRT gives a full arithmetic progression. Thus the S-supported part of H_T is at most 12 and of H_O at most 24. Every S-smooth candidate center b is bounded by those constants. For a sufficiently large those b are smaller than a and cannot reach the target; the original center is excluded independently by the integral corner gap. One may also compare their bounded maximum heights directly with the growing targets.

The restriction on a is a CRT progression, not a restriction that a be prime or a power of two. This only rules out finite-prime center banks for this chart. Other centers and other Pollock representations remain unrestricted.
