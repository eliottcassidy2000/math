# The marked Mondrian parity reads factor on a full CRT period

The [single-prime reflection](https://github.com/eliottcassidy2000/math/commit/b7488af8d9577fdca61fb74a76569618b97ca8a1) generally cannot be shared inside two actual prime blocks. There is, however, an exact joint symmetry and independence for the **fixed-depth periodic read**. This is a different sampling model, not independence at a uniform real tile count.

Fix distinct odd primes p and depths J_p≥1. Take n uniformly modulo 2·∏ p^(J_p). For each prime mark V_p=min(v_p(n),J_p), set m=n for odd n and m=n−1 for even n, and read the J_p signs according as floor(m/p^i) is odd (+) or even (−). These are periodic in n with period 2p^(J_p). The entire marked words at the different primes are **independent**, even without conditioning on the shared parity of n. Individually, the first V_p signs are plus. Given V_p=k<J_p, the rest are the stationary symmetric chain with stay probability (1+1/p)/2. This includes the exact law for the folded exponent max(B,J_p+V_p−B), where B is the count of plus signs.

## Proof

Write ε=n mod 2 and r_i=n mod p^i. Since p^i is odd, floor(n/p^i) has parity ε−r_i modulo 2. For i≤V_p we have r_i=0. If n is odd the quotient is odd; if n is even subtracting one decreases the even quotient by one. For i>V_p we have r_i>0, so replacing n by n−1 does not change the quotient, and its parity is ε−r_i. Conditional on V_p=k<J_p, the first nonzero base-p digit is uniform in 1,…,p−1 and hence has perfectly fair parity. Starting at i=k+1, the higher digits are independent uniforms on 0,…,p−1, so each increment of i flips the sign with probability (1−1/p)/2. The law is the same for either ε.

CRT gives independent uniform residues n mod p^(J_p) after fixing ε. Since none of their marked-word laws depends on ε, integrating over the shared parity preserves independence. Equivalently, CRT allows separate pointwise reflections of any subset of prime words: negate just those n mod p^(J_p) while keeping ε and all other residues fixed. For i>V_p the nonzero residue becomes p^i−r_i, flipping its parity, and for i≤V_p the sign and the marked valuation stay fixed. This swaps the axes at precisely the selected primes. The reflection is valid on the full period, not necessarily within any actual prime block or an intersection thereof.

The result identifies what must be accounted for in transferring to a true tile-count sample: the incomplete joint period and the varying depth marks, not a residual correlation from the common binary parity.
