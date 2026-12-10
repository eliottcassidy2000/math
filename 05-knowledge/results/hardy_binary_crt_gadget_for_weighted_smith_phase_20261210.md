# A binary CRT multiplication gadget implements the weight-three Smith probe

The [weighted three-mask result](hardy_weighted_smith_phase_probe_20261210.md) removes the gate 3^d≡1 mod p by giving only the coarsest mask weight 3. No entry actually needs to be 3. Add one auxiliary CRT factor with a subgroup of order 3, and the weighted matrix appears on the constant part of a **literal binary product table**. The other part has known Smith factors.

Fix p≥5 and N=p^e. Choose an auxiliary prime q≡1 mod 3 with q≠p; q=7 works except at p=7, where q=13 works. Let H≤F_q× have order 3. Write a,b,c for three distinct residues mod N of valuations (2,3,4). In the multiplication table mod Nq take the binary union of these five CRT labels:
```
(a,1), (b,1), and (c,h) for each h in H.
```
Work only at the coefficient prime p. The enlarged matrix has the following multiset of nonzero p-primary Smith exponents:
```
(q−1)/3 copies of  [ Smith_p(A_a+A_b+3A_c)
                      ⊔ Smith_p(A_a+A_b) ⊔ Smith_p(A_a+A_b) ] .
```
Here A_a,A_b,A_c are the original N×N exact-label masks. Units are counted as exponent zero; unused zero rows and columns are harmless. Thus divide multiplicities by (q−1)/3 and subtract two copies of the [known two-target Smith law](hardy_two_valuation_mask_union_smith_20261210.md). This recovers the gate-free weighted phase readout from an ordinary binary multiplication union.

## Why it works

CRT identifies a row with (x,r) and a column with (y,s). Rows or columns whose auxiliary coordinate is zero are all zero, since the selected labels have nonzero auxiliary coordinate. Invert s on the auxiliary unit columns so the auxiliary product test becomes a ratio test. Ratios in H force the row and column cosets in F_q×/H to coincide. Hence different cosets are completely disconnected, and they give (q−1)/3 identical blocks. Within each coset the two finer tests require equal auxiliary labels, whereas the coarse test accepts any pair. Its block is exactly
```
(A_a+A_b) ⊗ I₃  +  A_c ⊗ J₃ ,
```
with J₃ the all-ones matrix. It is binary because the fine and coarse product tests are disjoint mod N.

Over Z_(p), the three-dimensional fiber splits integrally as the constants and the zero-sum plane: the projection onto constants is J₃/3, defined since p≠3. J₃ acts as 3 on constants and as 0 on the plane, giving precisely the three summands above. This is a calculation of local Smith exponents, not a claim about the coefficient primes 3 or q globally.

The construction provides a literal multiplication-table counterpart to the distinction between a marked observable and information lost in a binary union. Three copies of the auxiliary interface suffice without putting numerical weights in the original entries. Combined with deliberate twists of c, it implements the [adaptive unit-phase probes](hardy_weighted_smith_phase_probe_20261210.md) using only binary target selections. No claim is made that there is a comparable gadget using only the original prime-power modulus.
