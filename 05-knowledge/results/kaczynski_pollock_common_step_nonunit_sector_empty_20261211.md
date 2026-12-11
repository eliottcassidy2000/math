# The full Pollock edge has no nonunit steps at all

2026-12-11. This closes the remaining restriction in Hadamard's [composite common-step edge theorem](hadamard_pollock_composite_common_step_edge_20261211.md). In fact the unit condition holds throughout the carry −1 bank, not just for the two short-gap ratios at the macroscopic edge.

Use Cauchy's [carry chart](cauchy_pollock_full_bank_macroscopic_step_edge_20261211.md) and denote by a_i the raw coordinates, v=−1−Σ a_i³, and r_i=a_i+E_i v the reconstructed offsets, E=(−3,−3,2,2,2). We have Σ a_i=Σ r_i=−1, v∈3Z, and

    m=30v²−3vΣ E_i²a_i−3Σ E_i a_i²+1,     D=Σ r_i²−m−v/3.
    
The full bank has m≡19 mod 24, m≡89 mod K and D≡220 mod 192K, with K=49·121·19·23·47 and L=192K. The common step G divides all r_i−r_j (the missing center translation cancels). We prove gcd(G,5L)=1 by assuming a prime p dividing 5L also divides G, so all r_i share one residue.

* p=5 is excluded because Σ r_i=−1.
* p=2 forces all r_i odd because their sum is odd. Then Σ r_i²≡1 mod 4, m≡3 and D≡0, so v/3≡2 mod 4 and hence v≡2 mod 4. Thus all raw a_i are odd because v is even. Every odd cube equals its argument mod 4, so v=−1−Σ a_i³≡−1−Σ a_i=0 mod 4, a contradiction.
* p=3 forces r_i≡1 mod 3, and a_i≡1 mod 3 as v∈3Z. Therefore a_i³≡1 mod 9 and v≡3 mod 9. In the D formula modulo 3 this gives D≡5−1−1=0, contrary to D≡220≡1.
* For each p=7,11,19,23,47 put t=−1/5 mod p, which is the required common residue. Then a_i=t−E_iv. Since ΣE_i=0, ΣE_i²=30, ΣE_i³=−30, substitution gives m=30v²−18v+1 and D=5t²−m−v/3 in F_p. The bank thus fixes v=3(5t²−89−220), but substituting in m gives the wrong answer in every case:

      p       7   11   19   23   47
      v       6    2   16   12   23
      m       0    8    2   11   41
      89      5    1   13   20   42   (residues mod p)

The proof uses no asymptotic, no primality of G, and no bounds on the raw residues. It applies to both signs of the bank chart when expressed in these same reconstructed coordinates.

## Consequence for the all-integer edge

In the setting of the composite common-step theorem, every witness above normalized step s>1/2 is already a unit modulo 5L. The previously proved mod-64 exclusion of the reversed ratio for odd steps therefore applies to every witness, and the earlier coarea formula counts the **entire** edge sector. In the notation of that theorem the count is (K₀+o(1)) A(s) H/√ε with exactly the same independent normalized step and radial laws. The prime steps alone still form asymptotic fraction 1/(K₀ log R). There is no nonunit correction factor to compute and no missing mass at the shared chart primes. This remains an asymptotic in the specified carry bank, not a Pollock coverage theorem.
