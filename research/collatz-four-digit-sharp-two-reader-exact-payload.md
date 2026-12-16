# Exact payload of the sharp two-reader four-digit Pell board

Transfer [the three-digit rectangle rule](https://github.com/eliottcassidy2000/math/blob/ffebe08df1da4d0bf78afb43f2c9e10cfc14c29f/research/collatz-three-digit-two-reader-exact-distributed-payload.md) to [the sharp four-digit two-reader board](https://github.com/eliottcassidy2000/math/blob/0fa44a830ab5af0e2878d1aa61bb1db6085ec1e7/research/collatz-pell-four-live-digits-two-read-sharp-ceiling.md). On this board the fixed binary payload is **59 bits, not 69**, for the unknown branch and all four live digits. The in-view target is the same for actual seeds on every allowed rung.

The larger prime is 66149270119, with signed order 8·523·3162011. Its raw address gives the branch and e mod 523 and 3162011. There are exactly A=2·523·3162011=3307463506 possibilities. The smaller prime is 6848993279, with signed order 29·3137·37643. Once the branch is given it reads e mod 3137 and 37643, with B=3137·37643=118086091 possibilities.

**The smaller encoder need not be given the branch.** The smaller signed order is odd and the two guarded branches have the same exponent coset modulo 29 (both are 9). Thus the raw labels available on the smaller board are identical for both branches; this is the same coset as a set of signed points, not a coincidence of two projection lists. The coset has no square fold, so the local encoder obtains the same exponent residues regardless of the unknown branch. The larger board never aliases the branches. These are independent local encoders: no prior reply or sign-bit side channel is needed.

The orders are coprime. For a fixed allowed branch, each compatible local exponent residue agrees with the original Pell seed guards at the appropriate gcd, and their simultaneous CRT has arbitrarily large positive representatives. In particular the possible local targets form the entire A×B rectangle. Holding the other target fixed shows that either party needs as many message symbols as its entire local alphabet, even if told the other party's response. The fixed binary lengths are ceil(log₂ A)=32 and ceil(log₂ B)=27 instead of the raw residue lengths 36 and 33. Centralized fixed coding also takes 59 bits, so there is no fixed-length separation loss on this board.

For the natural leading height distribution on a fixed rung, the A×B cells are uniform. The exact optimal expected prefix packet length for N equiprobable symbols is
```
 L(N) = ceil(log₂ N) − (2^ceil(log₂ N) − N)/N.
```
The separate packets use L(A)+L(B)=58.5648225696… bits on average. A centralized alphabet after seeing both residues uses L(AB)=58.5240354154… bits. Thus the prefix separation penalty is about 0.040787 bits, even though there is none for fixed-length packets. This is a communication cost on the fixed Pell family, not a fault or descent bound.
