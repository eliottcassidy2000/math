# The three-node scalar order does have a unique commuting Frobenius system

The [three-node obstruction](https://github.com/eliottcassidy2000/math/blob/e92877310492a454154f1ecb152e2a8a7e54d2ef/research/project-zeros-three-node-scalar-no-joint-frobenius-lift.md) rules out using **one** endomorphism for both bad primes. It does **not** rule out the usual torsion-free λ-ring requirement of **one commuting endomorphism per prime**. The scalar comparison order has exactly one such system. This does not identify it with the projective Lean adapter or construct an absolute shtuka.

In coordinates write
```
A = {(a,b,c) ∈ Z³ : b≡a mod 2, c≡a mod 3}.
ψ₂(a,b,c)=(a,a,c),    ψ₃(a,b,c)=(a,b,a),
ψ_p(a,b,c)=(a,b,c) for p≥5.
```
The two bad-prime maps commute, and their composition is (a,a,a). For p≥5 evaluation identifies A/pA with F_p³, where Frobenius is the identity. At 2 and 3 the maps above are the unique lifts established in the linked obstruction; they act differently on t, as required. For p≥5 any other lift would have to send t in each rational coordinate to one of {0,2,3} congruent to that coordinate's current mark mod p. The marks are distinct mod p, forcing the identity. The ring is additively torsion-free, so [Wilkerson's equivalence, as stated by Borger and de Smit](https://maths-people.anu.edu.au/~borger/papers/_all/GaloisTheoryAndIntegralModelsOfLambdaRings.pdf#page=1), gives the unique λ-structure.

For an element (a,b,c), the total λ-series is coordinatewise
```
((1+T)^a,
 (1+T)^b (1−T²)^((a−b)/2),
 (1+T)^c (1+T³)^((a−c)/3)).
```
This follows by substituting the commuting operations ψ_n in the usual Newton logarithm Σ_(n≥1) (−1)^(n−1)ψ_n(x)T^n/n. The exponents are integers, even when negative, and the coefficients lie in A: reduce the second coordinate mod 2 using 1−T² ≡ (1+T)^2 and the third mod 3 using 1+T³ ≡ (1+T)^3.

## What glues and what still does not

* Among the three node evaluations A→Z, only evaluation at 0 commutes with every ψ_p, when Z has the canonical system. Evaluation at 2 fails exactly at p=2 and at 3 fails exactly at p=3. These are all unital maps to Z, since the image of t must be a root of the defining cubic.
* A is the **largest integral λ-order** inside Q³ for this rational Frobenius system. Any integral order is contained in Z³. In any such λ-order with these operations, ψ₂(x)−x² is divisible by 2 in the order, so its second coordinate forces a≡b mod 2. Likewise ψ₃(x)−x³ forces a≡c mod 3. Thus the two jet gluing congruences define precisely the largest allowable order, not an obstruction to its existence.
* A reusable sufficient construction is a rational star with central coordinate x_0 and satellites x_i constrained by x_i≡x_0 mod m_i. For each p, replace satellite i by the center exactly when p|m_i. The maps commute and preserve the order. To check divisibility by p in the order, compare the i-th and central coordinates of (ψ_p(x)−x^p)/p. When p|m_i, the difference has numerator x_0^p−x_i^p divisible by p m_i by binomial expansion. Otherwise the numerator is (x_i−x_i^p)−(x_0−x_0^p), divisible by both the coprime p and m_i. Thus this star has a λ-structure for any positive m_i. For fixed rational operations the largest integral order replaces each m_i by its squarefree radical, by the same coordinate necessity argument. This does not assert that arbitrary collision graphs admit such a coherent center choice.

The single-map obstruction, failure of most evaluation targets as λ-maps, and existence of the commuting system are distinct conclusions. 
