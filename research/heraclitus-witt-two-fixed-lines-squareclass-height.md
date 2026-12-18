# Two fixed rational lines change both the determinant and the height budget

The [determinant-only result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9aaa6f7752e351c9d0aac463f0aef6e184cecf0d/sources/split-witt-determinant-squareclass-global-compatibility.md) realizes a signed squarefree class D by a primitive integral carrier of height Θ(sqrt(|D|)), without prescribing its action on any line. [The triangle invariant](https://github.com/eliottcassidy2000/absolute-shtuka/blob/45f0deffa21a09d959326b77dfa12113258734f0/sources/split-witt-triangle-squareclass-marked-transport.md) separately distinguishes PGL₂ and SL₂ transport. Here are exact restrictions when **the same matrix fixes named rational lines**.

Represent the two distinct lines by primitive integer vectors. Their bracket has absolute value N≥1. An integral unimodular coordinate change takes them to (1,0) and (x,N) with gcd(x,N)=1; shear to take |x|≤N/2. Height means entry sup norm in this normal chart (other fixed charts change bounds by fixed factors). Consider a primitive integral carrier invertible modulo N, i.e. its determinant is coprime to N; that local unit restriction is part of the theorem, not implied by fixing the two lines.

## The congruence is necessary and sufficient

A matrix fixing both lines must have the form

    G = [[a, x(b−a)/N], [0,b]],     a,b ∈ Z−{0},     a≡b mod N.

The eigenvalues are integers since the vectors are primitive. Substitution into the second eigenvector gives the off-diagonal entry, and coprimality of x and N gives exactly the displayed congruence. Therefore a primitive integral carrier fixing the pair, invertible modulo N and with determinant squareclass D, exists **iff D is a unit square modulo N** (take this condition as vacuous for N=1). Indeed det G=D m² for some nonzero integer m. Reduction modulo N gives Dm²≡a², with a,m units. Conversely choose a unit k with k²≡D mod N, use a=k² and b=D, and divide the entire matrix by its entry gcd to make it primitive. The divisor is a unit at N and changes the determinant by a square. Thus the obstruction is a square modulo the entire bracket, including dyadic prime powers, not just a determinant parity check at each place.

If one asks for **determinant exactly D** rather than its squareclass, the condition is stronger: there must be a signed factorization ab=D with a≡b mod N and gcd(D,N)=1. This follows directly from the matrix formula, and for squarefree D its diagonal already guarantees primitivity. For N=7 and D=11, D is a square unit modulo 7 but its only signed factor pairs fail the congruence. For the pair (1,0),(1,7), the primitive matrix [[4,1],[0,11]] fixes both lines and realizes the class with determinant 44. For D=13 the squareclass itself cannot be realized with a unit determinant at 7, since 13≡6 mod 7.

## Exact one-mark height and two-mark bounds

For squarefree D write

    F(D) = min_(d | |D|) max(d, |D|/d).

If only the mark (1,0) is fixed, with no other local conditions, the minimum height is exactly F(D). The upper bound is a diagonal signed factor pair. For the lower bound any integral carrier fixing (1,0) has nonzero integer diagonal entries a,b and determinant ab=D m². Each prime dividing D occurs to odd exponent in exactly one of a,b. Assign those primes to their respective entries, obtaining factors a₀,b₀ of |D| with |a₀|≤|a| and |b₀|≤|b|. This proves the lower bound even if square multiples of D are allowed.

For two fixed marks in the normal chart, the same lower bound holds. If the square-unit condition is met, pick a signed optimal factor pair A₀B₀=D. Because B₀/A₀ is congruent to D/A₀² modulo N, pick k with k²≡B₀/A₀, |k|≤N/2 for N≥2, or k=1 for N=1. Then a=A₀k², b=B₀ satisfy the congruence and

    H(G) ≤ max(|A₀|k², |B₀|) ≤ max(1,N²/4) F(D),

using |x|≤N/2; making the carrier primitive can only lower the height. In particular if |D| is prime and ≥max(1,N²/4), any admissible squareclass has minimum height exactly |D|: take A₀=1 and B₀=D. The lower bound |D| already holds with a single fixed line in this chart. Thus a determinant class that costs only Θ(sqrt(|D|)) without a marked line can require linear height with a mark. A third distinct line fixed pointwise would force a scalar projectivity, so only the trivial determinant class can survive.

A finite replay checked the square-unit lift for 1,095 signed squarefree test pairs 2≤N≤30 and 0<|D|≤100. This is a marked stabilizer test, not a price for arbitrary fully prescribed relative frames: those generally are no longer freely selectable. The [S-unit overlap viewpoint](https://github.com/eliottcassidy2000/absolute-shtuka) separates global choice of a determinant unit from its reductions. Here the bracket N forces the two eigenvalues to use the **same** residue, explaining the extra square condition without claiming global shtuka descent.

## Exact local singularity price when invertibility is relaxed

Keep the pair fixed over Z_p and let e=v_p(N)>0. Require *(p)-primitivity*: at least one matrix entry is a unit, but the determinant may vanish modulo p. For a specified determinant squareclass, the exact minimum determinant valuation is:

| prescribed class | minimum valuation |
|---|---:|
| odd valuation parity, any unit part | 2e+1 |
| even valuation parity, odd p, square / nonsquare unit | 0 / 2e |
| even valuation parity, p=2, unit 1 mod 8 | 0 |
| even valuation parity, p=2, unit 3 or 7 mod 8 | 2 max(0,e−1) |
| even valuation parity, p=2, unit 5 mod 8 | 2 max(0,e−2) |

There is no extra constraint at e=0: use a diagonal carrier with determinant valuation zero or one as needed.

For the proof, when both diagonal entries are nonunits, x is a unit and primitivity forces **exactly** v_p(b−a)=e. With different valuations, their minimum is e; the least possible sum of odd parity is 2e+1, attained by a=p^e and b=p^(e+1)U for the chosen unit U. With equal valuations t, write a=p^t A, b=p^t B. If t>0, one needs v_p(B/A−1)=e−t. If t=0, the congruence only demands ≥e, since a already supplies a unit. The unit class of AB equals the unit class of B/A. At odd p a nonsquare unit is never 1 modulo p, giving t=e; taking A=1 and a representative nonsquare B attains it. At 2 a unit of class 3 or 7 has difference from 1 of valuation exactly one, and one of class 5 gives exactly two. If that valuation is k, take t=max(0,e−k), A=1, and the corresponding odd B. Square classes use a=b=1. Unequal valuations with even sum are no cheaper (the first such sum is 2e+2).

This local tariff is stronger than determinant parity, but its placewise minima **need not be attained simultaneously by an integral matrix fixing the rational pair**. For N=7 and D=11 the placewise determinant valuation minima permit |det|=11; the exact signed-factor condition already shows it is impossible. Thus the locally cheapest singularity profile and the globally cheapest marked carrier are different problems. The local table was checked over finite residues for (p,e)=(2,1),(2,2),(2,3),(3,1),(3,2),(5,1); the proof establishes every unit class and e.
