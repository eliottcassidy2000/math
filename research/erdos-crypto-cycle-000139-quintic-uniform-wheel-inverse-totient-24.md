# 000139 — five-child exact uniformity is an inverse-totient-24 law

Cycle 206/223. Independent arithmetic. For unit multiset 5-sums the uniform wheel classification is:
* powers of two;
* p,2p,4p,8p for primes p≥7;
* 3,6;
* EVERY n with φ(n)=24 (the exact list 35,39,45,52,56,70,72,78,84,90; 52 and56 already in the second family).

This is a surprising exact appearance of 24, different from the cubic exceptional φ=8 and the absence of quartic composite-odd exceptions.

Proof. For odd prime conductor p≥7, let m=φ(n)/(p−1). The coefficient of z^5 in (1−z)^m/(1−z^p)^m is −binom(m,5), so m≤4. If there is no3 or5, this forces a single p≥7 to exponent1 and binary exponent≤3. At p5 the coefficient is m−binom(m,5). Its unique positive zero is m=6 since (m−1)(m−2)(m−3)(m−4)=120; thus φ(n)=24. At p3 the coefficient is m binom(m,2)−binom(m,5), so m=1 or12 (factorization m(m−1)(m+2)(m+1)(12−m)/120). Thus φ(n)=2 or24; among multiples3 the former means3,6. All binary conductors divisible4 vanish because five odd. For odd conductors only squarefree ones survive because h/rad(h)|5, and among φ=24 wheels there is no square factor5.

The inverse-totient list follows p−1|24: odd factors can only be 3,5,7,13, and only 3 has possible exponent2. Multiplying their totients with the binary factor gives exactly the displayed ten cases. For sufficiency all prime conductors vanish as above. The only possible additional odd conductors are 15,21,35,39 with m=3,2,1,1 respectively. For h15 the coefficient is binom(7,5)−3binom(4,2)−3=0. For h21 it is binom(6,5)−2binom(3,2)=0. For h35 it is 1−1=0 from the 5-factor. For h39 it is 1−1=0 from the 3-factor. The even conductor with exactly one factor2 merely negates the odd coefficient. Thus all are genuinely uniform.

Independent DP all n≤400 gives 171 uniform wheels, no mismatch. The unusual ones include n35,39,45,70,72,78,84,90 with counts respectively 2808,2520,2184,2808,2730,2520,2340,2184. At n72 the wheel has exactly 24 units and 36 parity-compatible sums; total binom(28,5)=98280, giving 2730 each.

## Structural use
The 3→4→5 transition is not monotonic. Under arity3 the composite ternary exceptions force φ=8, arity4 excludes all such wheels, arity5 makes φ=24 the universal exceptional band. Meanwhile the incidence *groups* actually become simpler at d5 (135). So a finite cutoff in a count can have an exact factor-law explanation without making the underlying structure equally exceptional. This is germane to the user's 3→5 Moore/Platonic and 24 symmetry ideas.

Roots:
* [THM-416 CM-density quantum totient ladder](../01-canon/theorems/THM-416-cm-density-quantum-totient-ladder.md): a hidden discrete lattice parameter can be an exact totient restriction.
* [Golden quintic fourth-root test](../05-knowledge/results/golden_quintic_recursive_colors_20261203/QUINTIC.md): precise arithmetic cutoff comes from resultant, here from factored coefficient polynomials.
* [LRC Cayley-Dickson tower](../04-computation/lrc_cayley_dickson_tower_s387.py): compare changing rung count under actual divisors, not just dimensions.
* Euler's five-unit Gilbreath all-wheel compiler is the peer counterpart: count and admissible physical collar are different registers.

No actual prime-height theorem follows just from this uniformity.
