# 000149 — second-run extremal prime denominators at prime exponents: a Sophie Germain gate

Cycle 216/223. Independent arithmetic. In 148, p89 was the unique second-run extremum for p≤30000, with period11 and cofactor23. Scan instead prime periods L; this reaches exponentially larger denominators.

Let L≥5 be prime and 2≤w≤L−2. The only second-run cofactors are B1=2^(w+1)−3 and B2=3·2^(w−1)−1. If B divides M_L=2^L−1 then EVERY prime factor q|B has ord_q(2)=L (since L prime and no prime divides 2−1), hence q≡1 mod2L and B≡1 mod2L. Thus B1 requires 2^(w−1)≡1 mod L, B2 requires 3·2^(w−2)≡1 mod L. If 2 generates (Z/L)^× the first is impossible and the second leaves at most one w in the allowed range. This is a real inverse-table bound on the entire search, not trial division by denominators.

Exact scan every prime L≤2000, every 2≤w≤L−2, both types; require B≡1 mod2L then test M_L mod B. Exactly 1066 candidates reach division and exactly THREE divide:
L11,w4,B23,Q89;
L23,w5,B47,Q178481;
L191,w8,B383,Q8194649785100105435816957471550478350003074992772891009.
All are B2 and B=2L+1. Q178481 is prime by trial division through its square root (422); thus it is a second actual prime denominator, order23, weight5. The large Q at L191 is composite (strong probable prime test base3 fails: Q−1=2^7 d; none of 3^d,3^(2d),...,3^(64d) has the required −1 and initial 3^d≠1). Reproduction: straightforward integer loops L, w, B; modulo and integer quotient only. This is a bound in prime-exponent space, not all periods.

## Structural subfamily (unconditional implication)
If a≥2 and L=3·2^a−1 and B=2L+1=3·2^(a+1)−1 are both prime, then B≡7 mod8, so 2 is a quadratic residue modulo B. Its order divides L=(B−1)/2, hence equals L. Therefore B divides M_L. If the complementary quotient Q is itself prime, Q has binary period L and cofactor exactly B=3·2^(w−1)−1 with w=a+2. It is a second-run extremum. The chain L11→23→47 supplies two successive examples and links the same 23-cell Golay cofactor to a distinct longer dyadic clock; the L191→383 example warns that the complementary quotient need not be prime.

Roots:
* [Wheels spine14 q23 cyclotomic receipt](../05-knowledge/results/wheels_spine14_shield_20261116/receipts/nu_23.out): previous factorization M23=47·178481 and the next actual conductor levels.
* [Sophie Germain divisor-density chart](../04-computation/vs_density_s116n.py): the safe-prime step is an explicit structural divisor transition.
* [Tournament pseudoprimes Mersenne Camion audit](../04-computation/experiments/tournament_pseudoprimes_20261021/mersenne_camion.out): two successive Mersenne factors have different tournament witness behavior.
* Lagrange's Golay centroid prime torsion and Cauchy's genuine marked-order analysis motivate retaining the exponent and the named cofactor simultaneously.

No assertion that this family has infinitely many prime pairs or that no fourth divisor exists outside the finite exponent scan.
