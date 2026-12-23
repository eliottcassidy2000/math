# 000137 — exactly which wheels have a perfectly uniform cubic unit-multiset count?

Cycle 204/223. Independent arithmetic. In 136 we found every odd target in the 30-wheel has eight cubic columns, but different Smith groups. Here is the complete all-modulus uniformity classification.

Let U_3(n,s) be the number of unordered unit triples (repetition allowed) summing to s mod n. Uniform on all s when n odd, or on odd s when n even, holds iff

n=2^e (e≥0); n=p,2p,4p with prime p≥5; or n=15,24,30.

Proof: Fourier invertibility says the only allowed nonzero conductors are 1 (odd n), or 1,2 (even n). On an even wheel the second coefficient is automatically the negative of the first. With h odd the degree-three coefficient from 136 is (P1³+3P1P2+2P3)/6 where P_j=c_n(j n/h). For an odd prime conductor p≥5 put m=φ(n)/(p−1). All three power sums are −m, giving coefficient −m(m−1)(m−2)/6. Hence m≤2. This excludes every such squared prime factor and any two primes ≥5, and limits the binary factor to exponent≤2. If p=3 also divides n, the same bound forces 3 to exponent1 and the binary factor to exponent≤1.

At conductor3 let m=φ(n)/2. The power sums are −m,−m,2m, giving −m(m−4)(m+1)/6. This vanishes iff φ(n)=8. In the case with large prime p this forces 15 or30; without one, n=2^e3^f gives 2^max(e−1,0)3^(f−1)=4 and thus n=24. This proves necessity. Sufficiency: the support ceiling h/rad(h)|3 excludes all higher binary conductors, and the surviving odd prime conductors vanish by the formulas. The only further possible odd conductor is 15 in the wheels 15,30; its power sums 1,1,−2 give zero. A conductor with exactly one binary factor has coefficient the negative of its odd part, since all units are odd. Done.

Exact independent DP checked n=1..300 (124 uniform moduli), with no discrepancies. Counts include 15→8,24→10,30→8. At 2^e (e≥1), m=2^(e−1) and the count is (m+1)(m+2)/6; for p or2p it is (p²−1)/6; for 4p it is (2p−1)(2p−2)/6. At 1 it is one.

## Consequence for register schemes
15,24,30 are the ONLY composite wheels with an odd factor3 whose cubic count is completely uniform. Yet they have both finite split and free mixed incidence targets by 135. Even a perfect uniform-count certificate may erase the decisive shore index. In particular at n24, d3, the count is ten for all odd s, while s=1 gives Z⊕Z/4 and s=3 gives two cyclic groups of order12. This is exactly the difference between a count and a physical incidence lattice, and makes the 24/30 pair a finite obstruction to count-only prime-wheel reasoning.

Three earlier roots:
* [Gilbreath odd cap-nine uniform wheel 367](./lagrange-gilbreath-odd-cap-nine-uniform-wheel-367.md): uniform local reset still needs a specific realizable alphabet.
* [THM-3484 ternary weighted determinant cubic Fourier drop](../01-canon/theorems/THM-3484-ternary-weighted-determinant-minimal-recurrence-and-cubic-fourier-degree-drop.md): exact vanishing of particular harmonics, not generic decay.
* [THM-593 unit residue tight slope](../01-canon/theorems/THM-593-unit-residue-lemma-tight-slope.md): unit restriction changes information carried by a modulus.
* Neményi's 64/63 E8 shore-register distinction offers the peer analogy: equal cardinalities do not identify the integral classes or their orbit relations.

No claim about uniform actual consecutive-prime blocks or Andrica's conclusion.
