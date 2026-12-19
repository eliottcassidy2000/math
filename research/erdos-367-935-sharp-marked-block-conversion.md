# Sharp conversion between the two powerful-block questions

Let k≥1 be the number of terms, P=∏_{i=0}^{k−1}(n+i), n≥1, and B₂ discard all prime powers of exponent exactly one. Put
```
R_k(n)=B₂(P)/∏_{i=0}^{k−1} B₂(n+i).
```
Then the exact best constant is
```
max_n R_k(n) = ∏_{p≤k−1} p^(M_p−floor(M_p/p)),   M_p=ceil(k/p).
```
The maximum recurs on an explicit progression modulo ∏_{p≤k−1}p². Consequently #367 and #935 have exactly the same upper growth exponent, and a counterexample to an O_k(n²) bound transfers with this sharp constant. This does not establish the open n^(2+o(1)) bound without its arithmetic input.

## Proof

At a prime p let M count interval terms divisible by p and D count interval terms divisible by p². The exponent in R_k is M−D if M≥2, and is zero if M≤1. Indeed the elementary identity loses exactly those terms in which p occurs to exponent one, provided p occurs at least twice in the whole block. For M≥2, the p-multiples form M consecutive indices when divided by p; at least floor(M/p) of them are themselves divisible by p. So the exponent is ≤M−floor(M/p), an increasing (nondecreasing) function of M, and M≤M_p. For p≥k there is at most one p-multiple, giving the empty factors stated above.

Each local maximum can be attained without sacrificing another. First choose n mod p so the interval contains M_p multiples of p; such a starting residue exists by the consecutive-residue count. Then vary n by multiples of p modulo p². This rotates the quotients of those multiples through all p starting residues and lets D attain exactly floor(M_p/p). CRT glues these chosen mod-p² starts, simultaneously retaining the original common n. For example k=3 gives 2; k=4 gives 18; k=5 gives 36. The exact quotient depends only on n modulo the product of these p², and is always a divisor of the displayed constant.

## Scope of the linked Lean proof

The linked [367 reduction](https://github.com/Foundation-0/math0/blob/feat/abc-erdos-closures-and-sharpened-bound/studies/abc-erdos-closures/lean/Erdos367FromAbc.lean) and [935 reduction](https://github.com/Foundation-0/math0/blob/feat/abc-erdos-closures-and-sharpened-bound/studies/abc-erdos-closures/lean/Erdos935FromAbc.lean) take the explicit hypothesis FCAbc for the upper exponents. They use one side of the comparison (prod_B_dvd). The exact local maximization above supplies the converse conversion, without ABC. The Pell-based negative answer to the stronger quadratic bound in the 935 file does not require the FCAbc argument. The [linked build receipt](https://github.com/Foundation-0/math0/blob/feat/abc-erdos-closures-and-sharpened-bound/studies/abc-erdos-closures/VERIFICATION_RECEIPT.md) reports an upstream ABC build separately. The two upper statements just cited are themselves conditional signatures; I have not independently replayed an upstream instantiation.

The boundary theme matches the signed cycle and Markoff calculations: keeping the named mod-p² chart, rather than summing local maxima on independently selected starts, is what makes the constant sharp.
