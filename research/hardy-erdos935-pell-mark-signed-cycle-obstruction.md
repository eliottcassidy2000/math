# Exact signed-cycle obstruction for uniform-side Pell mark banks

The [fixed-offset Pell allocation construction](https://github.com/eliottcassidy2000/math/blob/b1915acf97159cb673a94b7a4065cf74cc9494d5/research/erdos935-pell-any-fixed-offset-allocation-simplex.md) makes the whole return periods disjoint. If shared factors are allowed, there is an exact alternative test for its **prescribed congruence branches**.

Let each named offset have an odd bank modulus L_i and a label a_i. Choosing one side per offset asks for a common even j with j≡σ_i a_i (mod L_i), σ_i∈{±1}. For a square offset x_s² take a_i=s. For offset 2 one can instead work in the variable 2j with label 1 and labels 2s for all square offsets; the extra dyadic condition is then 2j≡0 (mod 4), independent of the odd moduli.

For each pair, put g_ij=gcd(L_i,L_j). If a_i≡a_j mod g_ij, equal signs are allowed; if a_i≡−a_j, opposite signs are allowed. If neither holds, the pair fails; if both hold, omit the unconstrained edge. For every remaining edge record its required sign product. A global solution exists exactly if no pair fails and **the required edge products multiply to +1 on every cycle**. Indeed choose the sign at one root in each component and propagate along a spanning tree. The cycle test checks every non-tree edge, and generalized CRT then gives the common j; parity may be appended separately. Thus graphs without cycles impose no compatibility beyond the individual edge checks. This is an exact test for the named congruences, not a classification of every j where the square divisibility happens.

## A triangle using actual Pell square marks, not formal moduli

Put α=3+√8, α^j=x_j+y_j√8 and n=x_j²−1. Mark prime squares at offsets x_s² using the following banks. Each indicated prime p is 43 mod 120 and has the exhibited odd modulus L=p(p+1)/4.
```
s     primes p          individual moduli L
1     643, 883          103523, 195143
15    1483, 43          550193, 473
103   2683, 5563        1800293, 7738133
```
The bank modulus is the lcm of its two displayed moduli. The pairwise gcds, in order (1,15),(15,103),(1,103), are 7,11,13. The labels agree, agree, and disagree by sign, respectively, and each comparison is nonzero at the shared modulus. Every pair of banks is feasible, but the sign product around the triangle is negative. No common uniform-side solution exists.

Allowing just **one offset** to use its two sides resolves it and is minimal. Take j≡s for the first five individual marks in the displayed order and j≡−103 at p=5563. An even CRT representative is 52837296795234023779017327108, with period 146332680684546729831568808698. For each prime directly check α^(2L)≡−1 mod p² in (Z/p²)[√8]. Since j is even and s and L are odd, the equivalent zero trace at index j−s or j+s follows on the marked side. The elementary identity n+x_s²=x_(j+s)x_(j−s) then places p² at the specified offset. Direct modular powering checked all six divisibilities for the displayed j. The terms need not be consecutive, and no claim is made about extra unmarked primes or an all-start upper bound.

This is the same signed-cycle check that appears when gluing named determinants, but the two available signs now select which actual factor of the square-offset Pell identity carries a given mark. Pairwise solvability does not certify solvability under the one-side-per-bank restriction.