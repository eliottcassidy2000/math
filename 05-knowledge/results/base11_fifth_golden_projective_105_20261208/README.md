# Base 11, fifth powers, and three different readings of 105

The [mixed-base guard theorem](../recursive_modular_clock_dictionary_20261208/README.md), [golden-quintic archive](../golden_quintic_moore_simplex_dimensions_20261207/README.md), [Berggren 105 replay](../platonic_symmetric_square_radix105_20261206/replay.js), and [level-11 torsion clock](../level11_simplex56_frieze_jacobian_20261206/README.md) meet through three different operations: raw digit powers, the determinant-one trace of a matrix power, and an honestly marked projective return.

## 1. The golden quintic is raw fifth power plus a hidden carry

The determinant-one trace polynomial is the [Dickson polynomial](https://arxiv.org/abs/1707.06877)
\[
D_5(x)=x^5-5x^3+5x,\qquad D_5(u+u^{-1})=u^5+u^{-5}.
\]
The difference from raw fifth power is −5(x−1)x(x+1), always divisible by 30, and the gcd of the differences is exactly 30 (take x=2). Thus a raw fifth-power sum of base-11 digits and a sum of their trace-quintic values agree modulo 30. But the address supplied by the base keeps exactly mod 10, not mod 30: base 11 makes the position weights 1 mod 10, and the power 5 preserves exactly the primes 2 and 5 among factors of 10. Modulo 105 the surviving digit-address factor is only 5. This separates “the two functions agree on the digit” from “the whole digit stream can forget the positions.”

Over F_11 the two golden traces solving x²−x−1=0 are 4 and 8. The raw monomial x^5 reads the Legendre sign of any nonzero x and sends these traces to +1 and −1, respectively. In contrast D_5 takes both to −2. Indeed before reduction the golden values are 2 cos(pi/5) and 2 cos(3pi/5); their fifth angle traces are both −2.

The whole F_11 trace digraph has a clean split:
* Eigenvalues in F_11^* have order dividing 10; their fifth powers are ±1. Trace collapses to ±2.
* Eigenvalues on the nonsplit norm-one torus have order dividing 12. Fifth power is invertible and its square is the identity. On their nondegenerate traces it fixes 0,±1 and swaps ±5.

For the signed triple (−7,5,−1), reduced mod 11 to (4,5,10), this samples **one collapsed golden trace, one swapped trace, and one fixed trace**. The raw outputs mod 11 are (1,1,10); the trace outputs are (9,6,10). Thus the ordinary power misses the distinction between the first two markings.

## 2. The same signed triple has a level-independent projective rotation

The map (x²−29)/4 on the numerators reproduces the rational period-three orbit of x²−29/16 after dividing each numerator by four. On those three named points it has exactly the same effect as the Möbius transformation
\[
U:x\longmapsto\frac{x-13}{x+3},\qquad
U=\begin{pmatrix}1&-13\\1&3\end{pmatrix}.
\]
This is the unique projective map of the triple with the chosen cyclic order. One can derive the formula by setting y=(x+1)/6: the addresses are −1,1,0 and their rotation is y→(y−1)/(3y+1). The cubic on the original numerators is x³+3x²−33x−35, so 105=3·35 is three times their product; this integer identity does not make the quadratic and projective maps equal away from the three marks.

Dividing U by 4 gives determinant one and trace one. Its cube is −I and its fifth power is its inverse. This is a literal example where fifth-power transport **reverses a marked 3-cycle while leaving its trace unchanged**: D_5(1)=1. The projective characteristic discriminant in this determinant-one chart is −3. Modulo 3 all three marked states specialize to 2, but the matrix retains nontrivial unipotent projective order 3. Modulo 5 and 11 the discriminant is nonsquare, and modulo 7 it is square. The three signed values stay distinct at all of those latter primes. The marks can thus disappear even when the operation has not been lost.

At modulus 105=3·5·7 the raw power and the trace quintic agree on the 3 and 5 components, where they are both identity. On the 7 component the raw power is inversion off zero, while D_5 swaps only 3↔−3. The raw power has 45 fixed residues mod 105; the trace quintic has 75. On the four residues ±2,±3 mod 7 the product of the two involutions has order 4, and they generate the dihedral action of order 8. In the binary-matrix clock this is fifteen copies of the same four-state motion, with all other addresses fixed. On the named triple the raw fifth powers mod 105 are (98,80,104); D_5 gives (98,5,104). Exactly the middle mark detects the 7-coordinate change. The first and last agree since their integer differences are respectively 1680 and 0, while the middle difference is −600.

The signed triple is centered at −1 with offsets ±6. More generally the difference between the sums of the trace and raw quintics over c−h,c,c+h is −15c(c²−1+2h²). At c=−1 this is the pure quadratic carry 30h²; for h=6 it is 1080. This is another actual instance of a signed cancellation exposing a lower-degree correction, not a new Hamiltonian-count formula.

## 3. The level-11 return and the {2,3,11} gate

The [level-11 newform](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/11/2/a/) has a_2=−2 and a_3=−1. The characteristic polynomials at 2 and 3 have discriminants −4 and −11. Keep the 3-Frobenius companion
\[
F=\begin{pmatrix}0&-3\\1&-1\end{pmatrix}.
\]
At 11 on prime-to-3 torsion the repeated eigenvalue is 5, which has order five, but F is **not scalar**. In fact the earlier [point count over F_(3^5)](../five_eleven_fifteen_thirtythree_synthesis_20261208/README.md) is 275, divisible by 11 but not 121: if the actual Frobenius were scalar modulo 11 its fifth power minus I would have determinant divisible by 121. Thus its order mod 11 is 55 and its projective order is 11. An eigenvalue-only fifth-power reading erases the order-five factor but leaves the nontrivial unipotent part. Equivalently the projective ratio trace is 2, and even D_5(2)=2 cannot tell that hidden transport is still active.

This is not just parallel numerology: the signed rotation U and this Frobenius F together generate PSL_2(11). Both determinants are squares mod 11; the unique projective fixed point of F is 6, and U sends it to 9. The powers of the nontrivial unipotent F form the full prime-field root subgroup at 6, and U-conjugation gives the corresponding subgroup at 9. In coordinates that name these two points 0 and infinity, they are the upper and lower elementary matrices, which generate PSL_2(11). This connects the rational three-cycle and the newform on the **same projective register**, while distinguishing their orders 3 and 11. It is not an identity of their original dynamical systems.

For comparison the replay generates 24 projective transformations mod 5, 336 mod 7, and 660 mod 11 from the same pair (U,F). At 5, F and U^(-1) have orders 4 and 3, product order 2, the octahedral rotation presentation. At 7 the word U²FUF³ is a nontrivial projective unipotent fixing 3; F moves that point to 2. The same two-root-subgroup argument gives PSL_2(7), and det(F)=3 is nonsquare there, giving PGL_2(7). These are not the same generators as the Berggren frame chart, even where a local group size agrees.

On the older 105 clock, keeping the **Frobenius companion state** rather than the bare digit address gives these three layers:
* At 3, the companion determinant is nonunit and one coordinate is erased. The formal companion recurrence here is not a two-dimensional invertible 3-torsion representation in characteristic 3.
* At 5, the two eigenvalues are 1 and 3, and projective ratio has order four. Fifth power leaves that return unchanged.
* At 7, the projective ratio has order eight. Its trace is (a_3²−2·3)/3=−5/3≡3. The quintic carries it to −3 while the raw fifth power gives 5. This is the nonsplit order-eight clock from the earlier simplex work, not the vanished mod-3 fiber.

So 105 offers three different prime rosters on the same board. The digit address retains 5; the raw/quintic comparison distinguishes the 7 slot; the Frobenius companion loses its independent 3 direction. Only the marked reader distinguishes a true collapse from a visible trace that has returned while the matrix has not. No transfer of this calculation to a universal Chan–Pak selector is asserted.

Replay: node verify.cjs.
