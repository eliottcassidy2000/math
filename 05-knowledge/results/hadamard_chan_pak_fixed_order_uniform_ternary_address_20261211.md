# Ternary address selection at fixed order after an arbitrary tournament height prefix

This is the odd-prime counterpart of the [full dyadic height-and-address theorem](https://github.com/eliottcassidy2000/math/commit/ebbb75d8d8efea5df3e3f55b42e5238ed1cf5b07). It differs from the [alternating ladder CRT dial](https://github.com/eliottcassidy2000/math/commit/e3d8b17c904bac9772a68608eb408e10d6b326b8) because here the height prefix can be **arbitrary** and the total order stays fixed as the address varies. It does not yet join the dyadic and ternary moduli in one witness.

After any prefix w, append three chosen contacts u, a guard g in {BB,BA}, and A^r B^(L−r) with L fixed and divisible by 48. If the allowed run lengths contain 3^(a−1) consecutive r-slots of each parity with r,L−r≥max(a,8), the lower Hamiltonian count can be prescribed arbitrarily modulo 3^a. The physical +2 reversal is intact. Requiring both run lengths also ≥|w| preserves the approximate normalized height previously selected by w. A two-contact guard fails this same uniform derivative criterion after w=ABBAA.

## Ternary affine coordinate

Both run operators are sums of commuting bin idempotents. Over the integers their powers therefore expand in the bases 0,1,2,3,4 (the two projected coefficient matrices need not commute with one another). Modulo 3^a at r,s≥a, the only surviving bases are 1,2,4. On a fixed parity lane r=r₀+2j with s=L−r, write x=4^j. The resulting count is a Laurent polynomial G(x) with exponents −2 through 2 over Z_3, since all surviving bases are powers of 2. The residues G(1) mod 3 and G'(1) mod 3 can be read at L=48 with r₀=8 or 9: the units 2 and 4 have period dividing 6 mod 9, and the obsolete 3-bases are already zero. In particular G'(1) is a unit exactly when the change r→r+2 is 3 or 6 mod 9, by expanding G(4)−G(1).

For x,y∈1+3Z_3, the divided difference of the Laurent polynomial is G'(1) mod 3; negative exponents cause no problem because x,y are units. Hence a unit read gives v₃(G(4^j)−G(4^k))=1+v₃(j−k). The map is bijective onto the selected mod-3 coset over any complete block of 3^(a−1) consecutive j's.

## All-prefix three-letter certificate

Use the exact 1227-state bin representation for the unsigned count. Initialize the four choices (guard, parity) with the pair of backward vectors reporting H mod 3 and the r→r+2 change mod 9. Under prepending letters, the orbit has 5832 exact paired vectors and 648 classes after refinement by the two readouts and the predecessor moves. All three-letter controls reach 26 classes. Their subset graph under arbitrary earlier prefixes has exactly 649 states; in each, the classes with a change of 3 or 6 cover all three residues mod 3. These finite closure assertions are checked by the attached replay. They prove the uniform assertion for arbitrary length of w. The same test with two letters and w=ABBAA gives only the good residues 0 and 2.

The gain is independent approximate height and a full ternary address at a fixed order, by an explicit ordinary integer length choice. Using the full dyadic dial at the same time requires common guard control, not merely independent existence of the two selectors.
