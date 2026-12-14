# All nondegenerate cubic Pascal marks share one generic wheel weight

This combines [Hadamard's cubic admissibility test](https://github.com/eliottcassidy2000/math/blob/b676cde443969532b45abafbe7de3d952fb59983/research/hadamard_gilbreath_cubic_prime_wheel_pascal_marks_20261214.md) and [exact split-prime weight for the minimal repair](https://github.com/eliottcassidy2000/math/blob/cdc20614b380cea65454bdc5bf33790e092bc906/research/hadamard_gilbreath_cubic_wheel_exact_fibers_20261214.md). In the [rootless wheel card](https://github.com/eliottcassidy2000/abstract-structures/blob/8f7d018ef4e71e86ebdec23de37695ecfc881d3f/abstract-concepts/gilbreath-rootless-wheel-colors.md), distinguish the full polynomial color from the number of translations that avoid roots.

## Exact split-and-cancel formula

For p≥5 and f(x)=x³+u x with u nonzero mod p, put χ=(−3/p) and let δ be the number of roots of 3x²+u=0. The conic x²+xy+y²=−u has p−χ points: complete the square to x'²+3y'²=−4u, then use the character sum for a nonzero norm level (or count the split or nonsplit norm fibers). Exactly δ of the points are diagonal. If n_i counts attained values having i distinct preimages, then n₂=δ. A critical root has multiplicity exactly two since u≠0, with the remaining root equal to minus twice that root and distinct. Conversely a cubic with exactly two field roots has a repeat. Two critical roots cannot produce the same value, since that would give multiplicity at least four.

Count ordered pairs of distinct points with equal value: 2n₂+6n₃=p−χ−δ. Comparing domain and image gives the number of missing values n₂+2n₃, which simplifies to **(p−χ)/3**, independently of δ. Thus the fraction of translates that avoid zero on a complete residue period is (p−χ)/(3p). The derivative-square bit changes the number of double fibers (zero or two) but cancels from the translation fraction. Affine changes of input and nonzero scales or translations of output do not change the fraction.

If u=0 the power map gives fraction 0 at p≡2 mod 3 and 2(p−1)/(3p) at p≡1 mod 3. For a nonconstant quadratic the fraction is (p−1)/(2p); for linear it is 0; for constant it is (p−1)/p.

## Apply to the Pascal marks

With positive integer marks (A,B,C), the doubled offsets are F(j)=2Aj+Bj(j−1)+(C/3)j(j−1)(j−2). Write D=6AC+3BC−C²−3B². At p≥5 not dividing CD, depressing and scaling the cubic gives nonzero u and therefore the universal fraction above. At p≥5 dividing D but not C use the cube case. At p≥5 dividing C use the quadratic case if p∤B, the linear case if p|B but p∤A, and the constant case otherwise.

At p=2 all offsets are even, so half the translations survive. At p=3, if 3∤C then j→j+3 cycles all values mod 3 (increment 2C), killing every translation on a full period of nine. If 3|C the period divides three. Then the fraction is 1/3 when 3∤B, 0 when 3|B but 3∤A, and 2/3 when 3 divides A, B, and C.

In particular, compare any two admissible positive mark triples with nonzero D. On any increasing squarefree wheel and prefixes covering each local period, their surviving fractions have **exactly the same prime factors outside the finite set of divisors of 6 C₁D₁ C₂D₂**. Once the wheel contains all those primes, the ratio of the two weights stops changing. Increasing the range of primes does not distinguish these triples by generic wheel volume, although their marked fibers, geometry, and gap budgets can differ. This concerns wheel densities, not prime occurrence or consecutiveness.

Finite replay: computed images directly for all 1055 depressed cubics over primes 5 through 97, including the degenerate coefficient zero.
