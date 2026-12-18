# The 110-halving Pell pins reduce to two unit valuations

For the [marked exponent-110 norm equation](https://github.com/eliottcassidy2000/math/blob/046bf208aac0074b8cd6f2248b8f6c9774fc73f4/research/collatz-cheap-square-gap-exponent-110-all-modulus-receipt.md), set D=(2^110+3)/7 and N=(47·2^110+253)/63. The integral unknowns obey X²−DY²=N, with 2^58 dividing X and 9 dividing Y. The [larger continued-fraction scan](https://github.com/eliottcassidy2000/math/blob/0630066de23b283cec7f311099381225ee46fc28/research/collatz-cheap-square-mark-110-integral-height-fence-488386395-bits.md) does not find a positive-norm representative. **Once one is found, its two pins do not require searching a long unit orbit.** Both are tested by the valuations of the square-root coefficient of a norm-one generator.

Let U=A+B√D>1 generate the positive unit group of norm one in the **marked integer order Z[√D]**. Let (X0,Y0) be any integral norm-N representative in one of the four CRT root classes. Write b2=v₂(B) and b3=v₃(B). The exact tests on that class are:

* **Dyadic.** The pin is reachable iff X0≡0 mod 2^min(58,b2). If b2<58, exactly one exponent class n mod 2^(58−b2) reaches it. If b2≥58, the unit cannot change the answer.
* **Ternary.** If b3=1, exactly one exponent class n mod 3 reaches Y≡0 mod 9, for every representative. If b3≥2, the pin already has to hold at the representative.
* The two exponent periods are coprime. If both tests pass, there are arbitrarily large positive integral pairs with both pins, not just a finite-modulus receipt. If b2=2 and b3=1, the pins follow from unpinned integral solvability in any class.

This is a reduction of the **remaining** computation, not a claim that a representative or the needed generator has been found.

## Dyadic proof: the orbit is one coset

D≡5 and N≡3 modulo 8. The norm equation forces Y odd and X divisible by four. The unit equation forces A odd and B divisible by four. For u=X/Y in the dyadic rationals with odd denominator, multiplication by U acts as

    u → (A u + B D)/(A+B u).

For an even u the denominator is odd and D−u² is odd. Thus one step changes u at valuation exactly v₂(B). Write U^k=A_k+B_k√D. Then v₂(B_k)=b2+v₂(k) for k≠0: odd powers preserve b2 by the binomial expansion, and doubling uses B_(2k)=2A_k B_k with A_k odd. Consequently the two orbit readings at exponents n and m differ at valuation exactly b2+v₂(n−m). This is an isometry after the initial digit scale. Modulo 2^58 it fills exactly the coset allowed by the initial b2 digits (or is stationary if b2≥58), giving both necessity and sufficiency.

## Ternary proof: a three-cycle or no motion

D≡1 and N≡7 mod 9. The two factors X±Y are units mod 9. The ratio V=(X+Y)/(X−Y) lies in the order-three subgroup of squares, since V=(X+Y)²/N and N is a unit square mod 9. The pin is V=1. Under U the ratio is multiplied by (A+B)² because A²−B²≡1 mod 9. Mod 3 the unit equation forces 3|B. The mod-9 multiplier is 1 if 9|B, and otherwise is a nonidentity element of the order-three subgroup. This proves the two cases. Once an exponent is found in the product of the finite cycles, increasing it by the product period makes both real coordinates positive and arbitrarily large, after choosing the sign of the starting representative positive in both embeddings.

## Why the representative must retain its root class and order

For two norm-N integral solutions in the same class X/Y mod N, the quotient (X1+Y1√D)(X0−Y0√D)/N lies in Z[√D]: both coefficient numerators vanish mod N from the common root congruence. Its norm is one. Thus the unit test is exact for the entire class, and one representative really suffices. Using the full ring of integers instead without recording the order can lose the original parity pins. Finally 139 divides D, N≡79≡45² mod 139, and −1 is a nonsquare at 139. Norm −N is impossible even before imposing the pins. A sign ambiguity in a principality computation therefore cannot be converted into a valid representative.

As in the archived [144/1440 marked receipt](https://github.com/eliottcassidy2000/math/blob/a757ef43a5d4ff16d3ff4150f5e7352b83a71a9a/abstract-concepts/collatz-square-mark-1440-false-pass-and-31-move-surcharge.md), this separates testing the value of a local mark from tracking it along the same integral orbit. The factor 5 that distinguishes those earlier receipts is not needed in this final pair of pins.
