# A wide Newton bank can have index one and a cubic coefficient bill

For a signed adjacent swap with left endpoint c, the polynomial z^(c+1)-z^c has coefficients (1,c,binom(c,2)) in degrees 1–3 in z−1. Thus these are the columns for first-jet-only cleanup. They authorize *formal integer combinations*, not repeated use of a physical pair.

**Theorem.** For D a positive multiple of 30 take four first-jet centers 0,D,2D+2,3D+1. They generate the whole three-row integer Newton lattice. Yet the minimum total number of signed coefficient units paying (0,0,1) is (56/15+o(1))D³ as D→∞. A fractional payment costs O(D⁻²), and even its optimal fractional cost is Ω(D⁻²). This grows like a fifth power as a ratio.

## Elimination

Write a=(a0,a1,a2,a3) for the coefficients, A=a1+2a2+3a3, and l=a2. The degree-one and degree-two requests force
```
a3 = −DA−2l
a1 = (1+3D)A+4l
a0 = −(1+2D)A−3l.
```
The remaining equation is −CA−Bl=1 with C=D(3D+1)(2D+1)/2 and B=5D²+2D−1. The numbers C and B are coprime: B is odd and is coprime to 3 and 5; a shared prime from D,3D+1,2D+1 would divide 1,10,3 respectively (multiply B by 9 or 4 for the last two substitutions). The remaining degree-two projection is onto because gcd(D,2D+2,3D+1)=1, and the degree-one projection is onto by the column at 0. Together with the exact degree-three unit these prove index one.

The modular identity C(145D−7)≡15 (mod B) follows from 50C≡29D+13 and (29D+13)(145D−7)≡750. Both 50 and 15 are invertible modulo B. Hence
```
15A = 7−145D+nB,   n≡7 (mod 15).
```
The least possible |A| is attained by n=7 for all sufficiently large D, and is (7/3+o(1))D². Substituting l=−(1+CA)/B gives
```
a = DA(-1/5,3/5,-3/5,1/5) + O(|A|+1)
```
uniformly across the entire integer solution line. Its least ℓ1 cost is therefore (56/15+o(1))D³. At D=30, (-11411,32982,-33569,11998) gives the unit directly.

For the fractional comparison take a3=0, a2=2/[(2D+2)(D+2)], a1=−(2D+2)a2/D, and a0=−a1−a2. The degree-three maximum column size is O(D²), which also gives the lower bound of order D⁻².

## What this changes

A named-center bank now needs a pair of certificates: saturation and an actual bounded coefficient budget in the needed directions. The costly direction is not hidden by a nontrivial Smith invariant; all Smith entries are 1. Slot-ready higher jets avoid the bill instead of searching for a better Bezout representative of this bank. For example adding a *literal* degree-three unit lets the augmented bank pay this direction exactly once without changing either preceding row. This is the integer-cost reason to search for local rectangles or signed overlaps before locking center positions. It makes no statement about achievable signs in an already frozen board, or occurring prime gaps.

Related: [projected Newton lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/projected-newton-lattice-for-unequal-moment-precision.md); [Hadamard’s eight-flip higher-jet repair](https://github.com/eliottcassidy2000/math/blob/08451b3b896b2643dbd314cd86162c73554cad95/research/gilbreath-consecutive-gap-smith-physical-eight-flip-generator.md); [Heraclitus’s local prime-power menu](https://github.com/eliottcassidy2000/math/blob/0a126e7936d8faa83f794eb5e6a05d5ac5e668a9/research/gilbreath-newton-prime-power-cleanup-sharp-level-limit.md).