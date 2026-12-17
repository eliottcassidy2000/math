# The 65,537 cooling separator is uniform across marked rays of the named 29-step repair

The [first odd separator on one displayed 29-step ray](https://github.com/eliottcassidy2000/math/blob/917fcd023cdfd66a9aa51b2730cc6a5878432e35/research/collatz-twenty-odd-cooling-branches-first-odd-modulus-65537.md) works on every marked Pell orbit for that **same affine word and norm**. There is no need to enumerate reduced representatives. This does not assert that a different length-29 word has the same threshold.

Write K=20945872230, N=4837154307850 and F=ε^24576. The marked coordinates satisfy X²−KY²=N, 32768 divides X, and 9 divides Y. Every such Y is odd, because K≡N≡2 mod 4 and X is even. The exact recurrence gives F=(1,147456) modulo 589824=9·65536, so multiplying by F preserves both marks and moves X by 32768Y modulo 65536. Thus it toggles the parity of the chord root c=X/32768 **for every start**, not only the published representative. The reconstruction u=(4c²+5)/(2^22+3^20) gives two cooling halvings when c is even and three when c is odd. The choice of even index class versus odd may swap between starts.

The original odd-order bound at every smaller odd modulus depends only on K and F, including the extra odd denominators of the marked height chart. At 65,537 the stride has order 8, its fourth power is −1, the nonzero norm N is a nonsquare, and F is itself a square in the split field. These facts do not depend on the starting point; the seed sees the separation even after squaring the coordinates.

## The general two-coset criterion

At an odd split prime with nonzero norm, let z be the starting first split coordinate, and let H=⟨F⟩ have even order. Put H_even=⟨F²⟩ and H_odd=F H_even. The unsigned X² residue sets of the two classes either coincide or are disjoint. They coincide exactly when **−1 or N/z² belongs to H_odd**. Equality of X² and the norm fixes Y², so the only possible identifications come from overall sign and conjugation. Overall sign multiplies by −1; conjugation multiplies the base by N/z² and reverses powers of F. Since H has even order it contains −1; if −1 is not in H_odd it is in H_even, and negative conjugation then adds no further cross-phase matches. Any operation that identifies one pair transports the whole coset. This is a criterion on a marked start in general; the nonsquare norm and square H above make it uniform.

Append to the pinned original replay:
```js
const M=589824n,[,UF]=unit([M]),G=pow(UF[0],24576n,M);
if(String(G)!=="1,147456"||D*G[1]%65536n!==32768n||G[1]%9n!==0n||
   N%4n!==2n||D%4n!==2n)throw Error("uniform toggle");
```


## One calibrated bit at the separating prime

At a prime where F has order eight and F⁴=−1, define R=2X²−N. On the displayed split prime, F=(a,b) has a²=1/2 and Kb²=−1/2, since F² has order four and real coordinate zero. Direct substitution into X'=aX+KbY gives R'=4aKbXY. Therefore
`R² + (R')² = N²`,
and F² sends R to −R. It follows that the single bit **“is (2X²−N)² equal to its value at the marked starting point?”** sees index parity. The two constant values are distinct: if they agreed, R at one step would be ±R at the other. Together with the sign reversal at two steps that would give a cross-phase equality of X², already excluded. The seed determines X², so only an equality test on a quadratic polynomial in the seed residue is needed, calibrated once per marked ray. This is not a claim that one uncalibrated character bit works across unrelated norms.
