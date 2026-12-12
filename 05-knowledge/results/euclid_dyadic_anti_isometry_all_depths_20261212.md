# Dyadic anti-isometries beyond the wild different: exact all-depth counts

Let A=Z_2[pi], pi^2=2. Let N_k(s) count matrices T over A/(pi^k) with T^t T=-I_s. This extends [Weil's different-length census](https://github.com/eliottcassidy2000/math/commit/f5d99c516a26045beeb3ad639778746f99c544fd) at k=3. The extra depths are not required for the normalized Frobenius graph, and these are counts of marked matrix charts, not global carriers.

Write d=s(s−1)/2, h=s(s+1)/2, and C=|O_s(F_2)| for the ordinary dot product. Then N_1=C, N_2=C*2^h and N_3=C*2^(2h−s). For odd s all higher counts vanish. For even s≥2:
```
N_4 = N_3 * 2^(d+1)
N_5 = N_4 * 2^(d+1)
N_k = N_5 * 2^((k−5)d)      k≥5.
```
Rank two gives the sequence 2,16,32,128,512,1024,... . Direct finite ring enumeration verifies the counts at k=4,5 (and scalar obstruction at k=4).

## One-step criterion

For a matrix T mod pi^k, fix a lift to the integer ring. It lifts as a solution to level k+1 iff the diagonal of (T^t T+I)/pi^k vanishes mod pi. This diagonal is independent of the lift. Adding pi^k C' changes that residual by P^t C'+C'^t P, where P is the orthogonal mod-pi matrix. The image is exactly the symmetric zero-diagonal matrices and the kernel has dimension h, so each passing chart has 2^h solutions at the next level.

## From level 3 to 4

Use Weil's expansion T=P+pi A'+2B and S=P^t A' over F_2. At level 3, S is symmetric with row sums g=diag((P^t P+I)/2) in the binary integer lift. At level 4, the diagonal pi^3 digit in each norm is exactly diag(S), so S must be alternating. The sum of the g_i is s mod 2: binary columns of P have pairwise even dot products, and their xor is the all-ones vector, since P preserves the characteristic vector of the dot product. Hence the total weight of those columns is s mod4. If s is even the off-diagonal degree map from symmetric zero-diagonal matrices onto even-sum vectors is surjective, with fibers of dimension d−(s−1). The eligible share is 2^(−(s−1)), and the one-step criterion gives N_4.

## From level 4 to 5

Since s is even, det(T)^2=1 modulo pi^4. Every scalar square congruent to 1 modulo pi^4 is already 1 modulo pi^5: write the scalar as a+b*pi, a odd. Its rational part modulo 4 forces b even, hence a²+2b²=1 mod8 and 2ab*pi is zero mod pi^5. The determinant expansion of T^t T=-I+pi^4 E therefore gives tr(E)=0 mod pi. So the possible diagonal obstructions lie in the even-sum hyperplane.

Multiplication on the right by I+pi² D with D an integral symmetric lift is a permutation of the level-4 solutions (the multiplier is orthogonal modulo pi^4). Modulo pi^5 it shifts the diagonal of E by diag(D+D²) over F_2, equal to the off-diagonal row sums of D. These fill the even-sum hyperplane. Consequently its obstruction values are exactly equinumerous, and a proportion 2^(−(s−1)) passes.

## Stable growth from level 5 onward

At k≥5 right multiplication by I+pi^(k−2) D with D diagonal preserves level k. The cross term adds pi^k D to the Gram multiplier because 2=pi², whereas the square term is zero mod pi^(k+1) since 2k−4≥k+1. Thus it translates the next diagonal obstruction by any prescribed vector. Exactly a fraction 2^(−s) passes, giving N_(k+1)=2^d N_k from k≥5. This is a census of all finite-level solutions; it does not say each passing chart lifts indefinitely.
