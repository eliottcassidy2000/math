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
