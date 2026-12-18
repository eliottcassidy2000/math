# The 146-halving ideal filter needs only one dyadic residue to decide existence

The [four-target norm reduction](./littlewood-collatz-146-four-ideal-targets-shared-ternary-clock.md) leaves a marked problem: if a narrow generator α of a target ideal exists, does its norm-one unit orbit meet all the marks? The shared ternary phase on mod 9 and mod 7 must be kept. This note replaces the remaining up-to-74-bit **existence** search by one low-precision residue. Computing a specific witnessing unit exponent can still use binary lifting.

## Exact test for a supplied generator and a primitive norm-one unit

Keep D=(2^146+3)/7, N=(47·2^146+253)/63, with target X²−DY²=N and pins 2^76|X, 9|Y, Y²≡1 mod7. Work in the maximal order of Q(√D). Let η generate its norm-one units modulo sign, oriented with absolute value greater than one in the first real embedding.

1. For each j=0,1,2 form αη^j. Keep only rows that meet both odd-prime pins and have integral X_j,Y_j in the sqrt(D) basis. The integrality test is also a shared three-phase condition: O/2O is F₄ (D≡5 mod8), and the suborder Z[√D] reduces to F₂. The norm N is odd, so its class is nonzero. The same j must pass all three tests.
2. Write β=±η³=a+b√D, with a≡1 mod4, and let t=v₂(b). For each kept row the existence of an exponent in that row is **equivalent** to

       X_j ≡ 0 mod 2^min(76,t).

No binary orbit scan is needed for this decision. If it passes, the admissible powers of β form exactly one residue class modulo 2^max(0,76−t); binary lifting finds it if desired.

## Proof of the dyadic equivalence

The cube of any unit reduces to 1 in F₄ and hence belongs to the sqrt(D) suborder. For norm-one elements of that suborder and D≡5 mod8, a is odd and 4|b by reduction mod 8. Choose the sign as above. Since (a−1)(a+1)=Db² and v₂(a+1)=1, v₂(a−1)=2t−1. On an integral candidate with X even and norm N odd, Y is odd. Multiplication by β changes X by (a−1)X+DbY, of valuation exactly t. The same calculation for β^(2^h) gives t+h, because each squaring multiplies its sqrt(D) coefficient by twice its odd constant coefficient.

Consequently the X values after the first 2^(76−t) powers (when t<76) are all distinct modulo 2^76. To compare two indices with difference of valuation h, apply the 2^h move an odd number of times: each increment has valuation t+h, and an odd sum still has that valuation. All values stay in the original X residue modulo 2^t, so these distinct values exhaust that entire fiber. If the initial X is odd, it stays odd and fails the displayed test; when t≥76 the required residue is already fixed. This also proves necessity and uniqueness of the admissible exponent class. Replacing η³ by its negative never affects a pin. Along the resulting infinite arithmetic progression of exponents, one may go far enough in the expanding real direction to ensure positivity in the orbit reconstruction.

The argument works in any D≡5 mod8 with odd N, a nontrivial unit clock, and the same sign-invariant pins at 2. For a sanity check, at D=5 use β=9+4√5. The point (X,Y)=(4,1) runs through every X≡0 mod4 modulo 256, while (6,1) stays X≡2 mod4. The unit phase considerations for the actual 146 word still require a marked generator. This does **not** prove any of the four ideals narrow principal or exclude the Collatz segment.
