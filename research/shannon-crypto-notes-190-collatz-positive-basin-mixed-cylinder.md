# Every dyadic–ternary cylinder has positive certified Collatz basin points

Circular pass 19/223. [Source 190](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000190-one-relator-membership-undecidable) claims undecidable subgroup membership using repeated arrows at different speeds in a coset graph, and its seminar extensions establish finite-quotient blindness of related Collatz subgroup carriers. Read intro, machines, and repeated-arrow idea. The following is an exact **positive-integer** basin construction, not a proof of general Collatz or a subgroup membership algorithm.

Write signed shortcut maps T_s(x)=x/2 for x even, (3x+s)/2 for x odd, s=±1. In both cases 1 is a basin target (plus enters the 1↔2 cycle, minus fixes 1). Let a prescribed finite parity word have length N and k>=1 odd steps at positions i=0,…,N−1. Its affine formula is
```
T_word(x)=(3^k x+sC)/2^N, C=Σ_{odd positions i} 2^i 3^(# odd positions after i).
```
The last odd contribution shows 3∤C. The word determines one start residue mod 2^N, namely −s C 3^(−k), and indeed all integral starts in that residue follow it: if a prescribed parity is wrong for the first time, the result has negative dyadic valuation; every later affine button lowers that valuation, so its final value cannot be integral. The same argument proves the affine formula itself by induction.

**Theorem.** Every finite parity word with at least one odd step has infinitely many positive integral starts following that exact word and then reaching 1 along a pure even tail. These starts lie in every specified residue modulo every power of 3. Consequently the set of positive integers reaching 1 is dense in the mixed 2-adic/3-adic completion for both signed rails.

Proof. Require the word's endpoint to be 2^L:
```
x_L=(2^(N+L)−sC)/3^k.
```
The congruence for integrality is 2^(N+L)≡sC mod3^k. Since 2 generates the unit group of Z/3^k, it is exactly one residue class L=L_0 mod T, T=2·3^(k−1). (Order modulo 3 is 2, and v_3(2²−1)=1, so the binomial/LTE induction multiplies order by 3 at every level.) Choose L_0>=0 and j>=0, large enough for positivity and 2^L>=1. Each x_j=x_(L_0+jT) is integral, follows the prescribed word and then halves L times to 1. For j≠j',
```
v_3(x_j−x_(j'))=v_3(j−j'),
```
because the numerator difference is a unit times 2^(T|j−j'|)−1 and v_3 of the latter is k+v_3(j−j'). Thus the x_j form a permutation of all residues modulo 3^b as j traverses any block of 3^b consecutive indices. Every given 2-adic cylinder has one prescribed parity word (the bijection follows by refining the next bit, or the residue formula), and if it contains no odd step, refine by appending one odd step. This proves simultaneous density mod 2^N3^b with infinitely many actual positive starts. The witness heights can be enormous. Nothing here bounds stopping times of an arbitrary prescribed integer.

## Exact remaining odd-period register
For any m coprime to 6, let P=ord_m(2)/gcd(ord_m(2),T). The family's residue sequence x_j mod m has exactly period P and exactly P distinct values, since 3^k is invertible and x_j equals an affine translate of a geometric cycle. Jointly with mod3^b the period is lcm(P,3^b), all positions distinct, rather than necessarily the product. The two coordinates are independent over one full period iff gcd(P,3^b)=1. This is a precise limit of the fixed-word, pure-even-tail construction; it does not establish density at arbitrary moduli.

Example plus rail word 110: N=3,k=2,C=5 so L≡2 mod6 and x_j=(2^(5+6j)−5)/9. Its first member is 3, followed by 5,8,4,2,1. At 41, ord_41(2)=20 gives P=10, independent of all 3-power residues. At 19, ord_19(2)=18 gives P=3; hence the mod19 register is entirely determined by the first ternary digit of the index j and therefore by x_j mod3. More generally as k grows, its P at 19 is 9,3,1 for k=1,2,>=3. The old 20-clock and mod19 seam thus have distinct exact roles here, not merely numeric echoes.

Three archive roots:
- [adaptive-quadratic-reads-symplectic-rank-and-leaf-divisibility.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-quadratic-reads-symplectic-rank-and-leaf-divisibility.md)
- [actual-prime-matching-reversal-sharp-52-phase-banks.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/actual-prime-matching-reversal-sharp-52-phase-banks.md)
- [chanpak-joint-endpoint-insertion-transitive-candidate-capacity.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chanpak-joint-endpoint-insertion-transitive-candidate-capacity.md)
Adaptive quadratic reads distinguish changing the selected register from changing the target; here one parity prefix is fixed and only the tail varies. Matching reversal prime bank preserves actual positions separately from formal residues; here the explicit geometric family proves actual integer realization, not just finite quotient feasibility. Joint endpoint insertion similarly needs a shared terminal target, implemented here by the single L parameter. No claim of a uniform descent proof or finite-table automorphism reduction.
