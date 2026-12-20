# Fixed binary two-plane reads: the missing distance classes

[Shannon's fixed noisy banks](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c7faa99ae8c4a6075ba7857b02af2b3e2cd991a1/research/shannon-witt-binary-two-plane-fixed-all-noise-budget.md) settle every odd minimum distance. Allow both wrong reports and flagged erasures. For any d≥4, N=2^d−1, both even minimum-distance classes also have simple exact optima:
```
D = 4q,     q≥1:  qN;                 unique, uniform multiplicity q.
D = 4q+2,   q≥0:  (q+1)N−3;           multiplicity q on a plane triple,
                                      multiplicity q+1 everywhere else.
```
Every plane triple works in the second line and these are all optima. Thus the number of optimal unordered banks in class 4q+2 is (2^d−1)(2^d−2)/6, independent of q. For d=4 the alternating odd-distance censuses 280 and 15 are joined by 35 for distance 2 mod 4 and one for distance 0 mod 4. This is a fixed membership-read problem for finite vector spaces, not a claim about a physical lift.

## Distance formulation

Let w_x be the multiplicity of a nonzero query vector. A bank handles every pattern of at most t wrong reports and s flagged erasures iff distinct plane report words have Hamming distance at least D=2t+s+1: if the distance is smaller one can erase up to s differing positions and split the remaining disagreements between the two words with at most t each. Conversely a common corrupted observation would force distance ≤2t+s. Plane pairs differ on a quadrilateral of four distinct nonzero vectors summing to zero, or on six points when they are disjoint. Every such quadrilateral is the difference of two planes.

## Distance divisible by four

Quadrilateral coverage is uniform by the action of GL_d(F₂), so averaging gives total multiplicity ≥qN. The uniform bank attains this and handles disjoint planes. At equality every quadrilateral has weight 4q. Fix z≠0 and pair x with x+z away from {0,z}. The sums of weights on any two distinct pairs add to 4q, and there are at least three pairs. All pair weights must therefore equal 2q. Since any two distinct nonzero vectors are paired for their own z, every vector has weight q.

## Distance two above a multiple of four

Put y_x=w_x−q. Every quadrilateral needs total deviation ≥2. No optimum has a negative deviation. To see this, suppose y_a=−k is minimal with k≥1. If the second smallest is y_b=−l≤0, pair points by z=a+b, excluding {0,z} and {a,b}. There are R=(N−3)/2 remaining pairs, each with total deviation at least 2+k+l, while y_z≥−l. Thus Σy≥R(2+k+l)−k−2l≥3R−1>N−3. If every other point is positive and k=1, their integral weights give Σy≥N−2. If k≥2, average the quadrilateral inequalities through a: GL_d(F₂) fixing a acts transitively on the other points, so Σy≥(N−1)(2+k)/3−k>N−3.

With all deviations nonnegative, if fewer than two points are zero then Σy≥N−1. Otherwise choose two zero points a,b and use the same pairing. It gives Σy≥2R=N−3. At equality z=a+b must be zero, and each remaining pair has total deviation exactly 2. Applying the argument to any two zero points shows that adjoining 0 to the zero set gives a vector subspace. Its dimension is at least two but not three: an affine plane avoiding zero inside a three-dimensional subspace would contradict the quadrilateral bound. Thus the zero set is precisely the three nonzero points of a plane, and each other point has deviation one by the paired sums. Conversely no zero-sum quadrilateral uses three points of a plane triple, since their sum would force its fourth point to be zero. Its weight is therefore at least 4q+2. Two disjoint planes meet the zero triple in at most three points total, so the difference on six points has weight ≥6q+3≥4q+2. This proves the claimed optimal banks.

The only small-distance exception to the positive-error formulas is D=1, the separate noiseless condition where two disjoint unread plane triples matter. Archive transfers: [marked observation](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) distinguishes a named omission from an averaged count; [quadrilateral constraints](https://github.com/eliottcassidy2000/math/commit/1020290c773140d35b856b52127bd799516b55da) separate overlapping planes from disjoint ones; the [atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) keeps the observation layer separate from any ambient lift.
