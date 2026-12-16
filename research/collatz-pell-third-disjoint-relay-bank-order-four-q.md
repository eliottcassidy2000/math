# A third disjoint raw Pell relay bank, from order 4q

The [order-q and order-2q banks](https://github.com/eliottcassidy2000/math/blob/0288506fa64f4150f20972fe9ba019acf78fcb3c/research/collatz-pell-two-disjoint-universal-raw-relay-banks.md) detect one wrong report. A third disjoint bank supplies correction: **at every link, at most six unshifted raw prime-power reads correct one wrong report, or recover from two flagged erasures**, on a fixed signed branch. No radical bound, sign bit, or shifted evaluation is needed.

Let q≥37643 be prime, U=5+2√6, U^j=A_j+D_j√6, and m=(q−1)/2. The new integer is
```
S4 = A_q/5,
U^(q−1) S4 = (U^(2q)+1)/(U²+1) = Φ_(4q)(U).
```
The quotient is integral by the reciprocal cyclotomic sum. At every prime p|S4 the order of U is exactly 4q, including modulo the full p^a dividing S4. Indeed U^(2q)=−1, and U²+1=10U excludes the only possible shorter order four away from 2 and 5. The odd A_j sequence (from A_0=1, A_1=5 and A_(j+2)=10A_(j+1)−A_j) excludes 2. At 3, U reduces to −1 in the ramified residue field, so A_q is a unit there (or use the recurrence). At 5, put X=U²≡−1 and evaluate (X^q+1)/(X+1)≡q≠0. In characteristic q that polynomial is (X+1)^(q−1), and U²+1 is a unit, so q is excluded too. The fixed denominator 14755320499 cannot occur, because its order P−1 has no prime factor q≥37643 except potentially 1614721, whose unit order at the denominator still lacks a factor four times q (v₂(P−1)=1). In particular the order-4q bank is disjoint from both earlier banks.

## Its full factors cannot all have one reflection center

The original rung fixes e modulo four once its signed branch is fixed. At p^a∥S4 a square-read collision of distinct q digits must be signed conjugation; both coordinates are units for such a collision, so the signs are rigid at every depth. The overall sign cannot create a different q digit. On a fixed phase ray there is at most one compatible reflection sign: the −1 shift is 2q, nonzero modulo four. Thus any factor gives either a decoder outright or a single reflection on q digits.

Suppose all factors fold at the same exponent-sum center c mod q, chosen with −m≤c≤m. Write ρ=(7−2√6)/5. For an aliased pair e,e', U^(e+e')=±ρ, with e+e'≡c mod q. Squaring gives U^(2c)=±ρ² because U^(2q)=−1. Consequently S4 divides the imaginary coefficient of (7+2√6)² U^(2c). This coefficient is
```
F(c) = 28A_(2c) + 73D_(2c).
```
It is nonzero, since a zero coefficient would force U^(2c)=±ρ², which is not integral. For |c|<m its absolute value is <65 U^(q−3), because |D_j|<A_j/2 and A_j≤U^|j|. This is <S4: S4>U^q/10 and U³>9³>650.

At c=m, multiply U^q by U^−1 to obtain F(m)=−6A_q+29D_q. Since gcd(A_q,D_q)=1 and S4|A_q, divisibility would force S4|29. At c=−m, the same calculation gives F(−m)=286A_q−701D_q, forcing S4|701. Both are impossible here. This rules out a common fold center. Therefore one full prime-power factor decodes the digit, or two factors with distinct centers do.

## Fault guarantee

Use one such bank from each order q, 2q, 4q family. The primes are pairwise disjoint between banks. With one arbitrary wrong report, the two unaffected banks decode the same digit; the unique majority among valid bank decodings is correct. With two erasures, some bank is intact. The argument applies at every finite stage of the marked Pell witness construction; it does not prove Collatz descent or preserve arbitrary marks on one finite seed.

The dictionary is to an [odd-cycle noisy packet](https://github.com/eliottcassidy2000/abstract-structures/blob/486acd768034b6b7b93329fd8a1a4ed4a4c01258/abstract-concepts/odd-cycle-hamming-payload-sharp-fault-budget.md): place redundancy across independent full decoders, rather than asking one folded read for more local precision. The [lifted-reflection obstruction](https://github.com/eliottcassidy2000/math/blob/544a19058e74f002ea1c160e4256b440fdbcd33e/research/collatz-pell-folds-survive-every-raw-depth-one-exponent-mark-breaks.md) is why those extra local digits are not themselves backups.

```js
const U=[5n,2n], mul=([a,b],[c,d])=>[a*c+6n*b*d,a*d+b*c];for(const q of [7,11,13,17,19,23,29,31]){const a=[[1n,0n]];for(let j=1;j<=2*q;j++)a.push(mul(a[j-1],U)); const S=a[q][0]/5n; if(a[q][0]%5n || mul(a[q-1].map(x=>S*x),[50n,20n]).join()!==(a[2*q][0]+1n)+","+a[2*q][1])throw Error("identity");for(let c=-(q-1)/2;c<=(q-1)/2;c++){const j=2*Math.abs(c);const F=28n*a[j][0]+73n*a[j][1]*BigInt(Math.sign(c));if(F%S===0n)throw Error("center");}}
```
