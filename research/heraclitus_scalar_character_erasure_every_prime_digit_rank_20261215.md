# Sharp character-mark erasure thresholds at every digit and rank

[The rank-three erasure code](https://github.com/eliottcassidy2000/math/blob/8a3c1b01e796c3a1b9a28d5e3bf0db015684a912/research/ramanujan_project_zeros_rank_three_character_erasure_code.md) and [the all-rank lowest-digit theorem](https://github.com/eliottcassidy2000/absolute-shtuka/commit/83a4f81ce18a834fd1fc1b68011e0d3b6b57b643) concern the first divided digit. The higher digits have their own exact sequence. Fix the identity value in the rational character lattice of (C_p)^r, and require the changes on erased cyclic-subgroup marks to be multiples of p^a. The sharp number of erased marks needed to change a digit at p^a is

    2 p^(r−1−a)  for 1 ≤ a ≤ r−1,
    1            for a = r.

For example rank four at p=3 has exact thresholds 18, 6, 2, 1 at digits p, p², p³, p⁴. These are adversarial minimum erasure sizes, not claims that every set of that size fails.

## Integer character congruences give flat sums of the appropriate dimension

Let P be the projective points (cyclic-subgroup marks). Write the difference of two candidate line values as p^a d_L, keep the identity difference zero, and let D=Σd_L. The scalar function on the group is constant on the nonzero multiples from any projective point. Its complex Fourier coefficient at a nontrivial linear character with kernel H has numerator p^a(pΣ_{L⊂H}d_L−D), because the sum of the nontrivial powers of a p-th root is −1. The trivial coefficient has numerator p^a(p−1)D. Both denominators are p^r. Hence the function is an integer virtual character exactly when

    D ≡ 0 mod p^(r−a),
    Σ_{L⊂H} d_L ≡ 0 mod p^(r−a−1)  (for each hyperplane H),

for a≤r−1. Rationality causes no additional restriction here: these Fourier coefficients are integers constant on Galois orbits, each realized by inducing the cyclotomic representation of the corresponding C_p quotient. For a=r there is no condition and a singleton works.

Take a vector subspace E of dimension a+1 (projective dimension a), and put c=r−a−1. If c=0, its sum is D. Otherwise sum the hyperplane conditions over all H containing E. Each projective point in E occurs (p^c−1)/(p−1) times; each outside occurs (p^(c−1)−1)/(p−1) times. Their difference is p^(c−1). Since D vanishes modulo p^(c+1), the E-sum vanishes modulo p. The normalized leading digit d mod p is therefore in the dual of the point-versus-a-flat incidence code of PG(r−1,p). Notice the shift: restricting to just mod-p *hyperplane* incidence can miss the relevant lower-dimensional checks.

For a≤r−2 the distance and minimum-word classification are [Lavrauw, Storme and Van de Voorde, Theorem 12](https://arxiv.org/pdf/1201.3291#page=12). Their reduction pushes a hypothetical smaller word from a point on appropriate secants and tangents, reducing the incidence dimension to points and lines, where the bound is [Bagchi–Inamdar’s](https://doi.org/10.1006/jcta.2002.3265). In our parameters the minimum weight is 2p^(r−1−a). At a=r−1 the condition is just zero total mod p and the minimum is two.

## Minimum patterns lift over the integers without enlarging support

Let m=r−a. In any projective m-flat W, take distinct hyperplanes U,V of W and set d=1_U−1_V on its points, zero outside. It has support size 2p^(m−1), total zero, and each ambient hyperplane sum is 0 or ±p^(m−1): its intersection with W is either all of W or a hyperplane, and in the latter case it meets U and V in equal smaller flats unless it equals exactly one of them. Thus the two integer congruences hold without moving any other mark. A nonzero integer multiple prime to p generates any scalar leading digit on that support. This verifies that the geometric minimum is achieved in the actual integral character lattice, rather than just in its mod-p relaxation.

All sharp supports arise this way by the cited classification (for a=r−1 they are simply pairs). For p odd, the positive and negative pieces of a minimum word span their respective U and V and determine W. The number of minimum words is therefore (p−1) times the number of W times binom((p^(m+1)−1)/(p−1),2). For p=2 the symmetric difference equals a hyperplane complement in W, so the number is the number of W times (2^(m+1)−1). A minimum support supports only a one-dimensional code: cancellation at a coordinate would otherwise make a smaller nonzero word. At binary rank four the counts at digits 1,2,3 are 15,105,105 respectively. [Replay](heraclitus_scalar_character_erasure_every_prime_digit_rank_20261215.js) tests every binary rank-four residue candidate in the three incidence codes and checks 56 exact integer witnesses over primes 2,3,5,7 and ranks 2–5.

This proves the thresholds and all their minimum supports. It does not assert that each arbitrary codeword of the dual incidence code has an integral lift with exactly its original support. Nor does it identify the scalar lattice with the Lean projective endpoint.
