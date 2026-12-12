# Exact three-orbit heat imbalance is an Eisenstein minimum

[Gauss's physical moment-lift theorem](https://github.com/eliottcassidy2000/math/blob/a526394e96f229ff6ad87d93e9d0c41fdc611471/05-knowledge/results/exact_physical_heat_moment_character_lift_20261212.md) finds the exact two coordinate divisibility conditions when there are three signed doubling orbits. The integral imbalance is not obtained by minimizing the two valued coordinates separately. In this case it has a closed shortest-vector solution.

Let p be an odd prime with H=<−1,2> of index three in F_p^×, h=|H|. For any moment cutoff R let e₁,e₂ be the two nonconstant character exponents given by Gauss's exact theorem (at a= h and 2h). We count **normalized folded positive imbalance** Σ max(v_i,0) over the three signed orbit values v_0,v_1,v_2. It is a lower bound for visible mass after multiplication by p h/2, but is not asserted to equal total visible mass of an optimal physical lift.

Let ζ be a primitive cube root of unity and choose a factorization p=ππ̄ in the Eisenstein integers, labeling π to correspond to the first character. Write
```
(1−ζ) π^e₁ π̄^e₂ = A+Bζ.
```
Then the exact least nonzero normalized folded positive imbalance among physically liftable vectors is
```
max( |2A−B|, |2B−A|, |A+B| ) / 3.
```
All minimizing imbalance vectors are obtained from this generator by multiplication by an Eisenstein unit, which permutes coordinates cyclically or changes the overall sign. Complex conjugation interchanges the two character labels and leaves the numerical answer unchanged.

## The lattice and its metric

Index the orbits cyclically with the quotient of order three. The map from the integer sum-zero lattice to the Eisenstein integers is F=v_0+v_1ζ+v_2ζ², with A=v_0−v_2 and B=v_1−v_2. Its image is exactly A+B≡0 mod 3, i.e. (1−ζ); its inverse is the triple (2A−B,2B−A,−A−B)/3. Since p≡1 mod 3, evaluating at the two nontrivial cube roots in Z_p identifies the nonconstant Fourier coordinates with the completions at π and π̄, up to the unit 3. Consequently Gauss's exact conditions say precisely F∈(1−ζ)π^e₁π̄^e₂ Z[ζ]. They are sufficient for physical lifting when the common filter is free, by that theorem. There are no other prime factors in the lifting condition.

For such a triple put T=max |v_i|. With three entries summing to zero, T equals the sum of the positive entries. Also
```
Norm(F)=(3/2)Σ v_i²,   (9/4)T² ≤ Norm(F) ≤ 3T².
```
If one entry has largest magnitude T, the other magnitudes sum to T; their square sum lies between T²/2 and T². Let N_0 be the norm of the displayed generator. Units preserve T. Any nonunit multiplier has norm at least three (2 is inert, 3 is ramified), so its T²≥N_0, while the generator has T²≤4N_0/9. Thus no nonunit can minimize the specified metric. This optimization is exact without equating Euclidean norm and rectangle mass for arbitrary vectors.

## Conductor 31

Take π=6+ζ, of norm 31, up to the character labeling.

* At moment 11 the exponents are (1,0). The generator gives (6,−5,−1), hence exact normalized imbalance 6 (folded visible lower bound 930).
* At moment 21 the exponents are (1,1). The generator gives (31,−31,0), hence exact normalized imbalance 31.
* At moment 311 the exponents are (12,10). The generator is 31^10(1−ζ)π²; its triple is 31^10(35,−24,−11). The least normalized imbalance is 35·31^10, not just a multiple of 31^10.

A lower folded imbalance is impossible and at least one finite physical signature realizes an optimal folded vector. The gap between this optimum and minimal total visible mass remains open.

## Repunit jump rails give an exact rotation law

Combine the characterization with [Euler's repunit-address jumps](https://github.com/eliottcassidy2000/abstract-structures/commit/6a2d7431bedbb7b40405e18a111c32e488fd86b8). Write h=(p−1)/3. Along the first rail R_s=h p^s+1 the two exponents differ by **exactly s+1**. Along the second rail R'_s=2h p^s+1 they are exactly equal.

Indeed e_a(R) counts, with multiplicity 1+v_p(n), the positive integers n≤R−1 with n≡a mod p−1. For each j≥0, count the n with p^j|n by dividing by p^j, which preserves the class. For j≤s the endpoint on the first rail is h p^(s−j), congruent h, and there is exactly one more positive representative of h than of 2h below that endpoint. On the second rail the endpoint is congruent 2h, and the two counts agree. For j>s there are no positive terms, since 2h<p.

Hence on the first rail, after stripping the common rational p-power, the shortest-vector generator is (1−ζ)π^(s+1). Its angle modulo π/3 is equidistributed as s varies: a rational angle would make π/π̄ a root of unity, contradicting the distinct prime ideals above p. Thus the least normalized imbalance divided by the square root of its Eisenstein norm has an exact limiting distribution. Writing F=|F|exp(iθ), Fourier inversion gives T/|F|=(2/3) max_j |cos(θ−2πj/3)|. Fold θ into [0,π/6], where it is uniform. The distribution function on [1/√3,2/3] is
```
P(T/|F| ≤ t) = 1 − (6/π) arccos(3t/2).
```
The second rail has a fixed shape (1,−1,0) up to scaling and units. Thus the two disjoint local jump clocks do not merely change the number of digits; they induce rotating versus fixed geometric shapes of the exact minimizing imbalance.
