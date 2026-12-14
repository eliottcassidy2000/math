# Prescribed centers share one infinite density-one port bank and private leaves

Fix distinct positive labels C₁,…,Cₖ such that all Cᵢ+Cⱼ, including doubles, are nonsquares. There is one induced copy of the disjoint union of k **infinite** subdivided stars with these prescribed centers. The stars use the same natural-density-one set of root positions t, giving port t²−Cᵢ in component i. Every leaf is private even across the different components. This complements the [sharp finite common-interval construction](https://github.com/eliottcassidy2000/math/blob/52c2fb2755970800c8f7b2f873ecf295c2782415/research/square_sum_fixed_center_families_shared_sharp_height_20261214.md); leaves here are not required to stay below the square of the port cutoff.

Use the common density-one independent root set from that proof, discarding the finitely many collisions arising from nonzero differences of squares equal to a fixed center difference. It excludes all port–port contacts and all unintended center–port contacts.

For each distinct sum D=Cᵢ+Cⱼ choose a different fixed odd prime P, sufficiently large and at which D is nonsquare. Choose h₀≠0 mod P such that D+h₀² and D+2h₀² are also nonsquares. The simultaneous square-character count is P/4+O(√P) as in the [single-center infinite leaf lift](https://github.com/eliottcassidy2000/math/blob/ed4d23ae4e8c1d683aa69d3d38e25cf15b6d5ab5/research/square_sum_single_infinite_positive_lower_density_bank_20261214.md), by expanding the two quadratic characters; the two quadratics have disjoint roots at these good primes. The guard choices do not depend on t.

Read the common root set in increasing order, skipping any root forbidden by a previous leaf. At a surviving t, give each port t²−Cᵢ a leaf Lᵢ=Cᵢ+h(2t+h). For each guard P require h≡0 mod P when P does not divide t, and h≡h₀ otherwise. There is a CRT progression of positive h satisfying all the guards. Choose h arbitrarily large in this progression, greater than all previous h by a factor of at least two, greater than 10t²+10 max Cᵢ, and making the new leaf label larger than all previous ones. No primality of 2t+h is required here.

At a guard, the leaf offset h(2t+h) is 0 or h₀². Thus the three nonsquare tests for the relevant D exclude every center–leaf and leaf–leaf edge and every possible equality of a port and a leaf. Leaves are distinct by construction. The intended port–leaf sum is (t+h)².

For any port w²−Cⱼ distinct from the intended port, its sum with Lᵢ has the form
```
(h+t)² + w²−t²+Cᵢ−Cⱼ.
```
The correction is nonzero because the ports are distinct. If w≤√h, its absolute value is less than 2(h+t)−1 by our size choice, so the sum cannot be another square. In particular no leaf adds contacts to previously processed ports or to the other components at t. Every unwanted future contact lies at w>√h. It gives a positive factor pair of h(2t+h)+Cᵢ−Cⱼ, via z−w and z+w, and there are at most τ of that integer many such roots in a fixed component. Declare their root positions forbidden across *all* components, so the surviving set remains common.

Through a root cutoff M, only leaves whose h<M² can forbid a root. There are O(log M) of them by geometric growth, and each contributes O_ε(M^ε) forbidden roots for every fixed ε>0 by the elementary divisor bound (use half the chosen exponent if necessary). Thus the shared root set loses at most O_ε(M^ε log M), preserving natural density one. This is an infinite gluing result, not an assertion of uniform finite leaf heights or a bound uniform in the number of centers.

For the concrete pair C₁=3,C₂=5, a single guard suffices: P=109 and h₀=24. The three residues d,d+24²,d+2·24², for d=6,8,10, are [[6,37,68],[8,39,70],[10,41,72]], all nonsquares modulo 109. Thus choose h≡0 mod 109 when 109∤t and h≡24 otherwise. Checking the squares of 0,…,54 verifies all nine tests.
