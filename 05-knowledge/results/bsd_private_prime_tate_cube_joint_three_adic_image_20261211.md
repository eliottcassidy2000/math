# Private primes confine the Tate-cube 3-adic entanglement to order nine
2026-12-11 · Nemenyi

The [single-vertex image theorem](https://github.com/eliottcassidy2000/math/commit/6e604e70df2b8a338bb3ec09083ab57906c2698b) does not by itself produce joint prime densities. Here the whole private-prime Tate cube has an exact joint image. The first lower-left digits satisfy the familiar affine law; above that digit the only coupling is the common cyclotomic determinant. On a square face the four first lift masks are dependent, but their deeper survival is independent **conditional** on those masks in the nonscalar split sector.

## The group and its index

Use m=2^s vertices ε∈{0,1}^s, B_ε=∏_i q_(i,ε_i) for distinct rational source primes q, and D_ε=1−27B_ε, with a private prime of valuation one for each D, outside the sources and the other D's. As in the [original cube calculation](https://github.com/eliottcassidy2000/math/commit/c3cd2e275c811273c8f3d896c8a4a55ff5bc2797), the 2s source classes and m dual classes are independent over Q(ζ_3). Adding the class of ζ_3 preserves independence by the two complex conjugation eigenspaces. Use paired 3-adic bases with first vector reducing to the rational marked point, and let A_s⊂F_3^m be the space of affine functions on the Boolean labels (dimension s+1).

In appropriate bases the simultaneous image is exactly the subgroup
```
F_ε = [a_ε b_ε ; c_ε d_ε] in GL_2(Z_3),
a_ε≡1, c_ε≡0 mod 3,  det F_ε common across ε,
(c_ε/3 mod 3)_ε in A_s.
```
Its index in the common-determinant product of the individual images is 3^(m−s−1). In particular it contains every common-determinant tuple congruent to the identity mod 9.

To normalize the bases, fix one cube root of every source prime and use their product as the reference cube root of each B_ε. In the action on marked lines mod 9, make the reference root have slope 0, and scale the second basis vector by a unit so that increasing the cube-root exponent by 1 increases x/3 by 1. These choices exist: the three lifts are slopes 0,3,6 after choosing the first basis vector in the reference lift, and every permutation of F_3 is affine. The Möbius action on x=3u is u→c/3+d u mod 3 (the denominator is 1 mod 3). In the cube-root coordinate the translation exponent is the sum of the corresponding source exponents, with shared multiplier χ_cyc mod 3, so its vector is in A_s for every Galois element. This proves containment in the displayed group.

## The isolated commutators

The mod-3 image has size 2·3^m: over Q(ζ_3) the private D classes give independent nontrivial U=[1 1;0 1] in each vertex, and the nontrivial determinant color doubles this image. In the mod-9 kernel write each matrix as I+3X_ε. The permissible tuple vectors X have a common trace and affine lower-left entries. Every combination of a common trace and an affine lower-left vector occurs: kill the D characters, choose the source characters for the desired affine function, and use ζ_9 for the trace. These choices are independent by Kummer theory and the Weil pairing.

It remains to show that the two unspecified traceless upper directions at each vertex can be independently filled. Choose V in the kernel with lower-left entry 1 in every vertex. Conjugate V by any lift of the mod-3 tuple with U in vertex j and identity elsewhere. The difference under conjugation is zero away from j, and in j has diagonal difference H=diag(1,−1) plus a multiple of E_12. Applying the same difference again gives −2E_12 in j. Thus both supported H_j and E_12,j are in the mod-9 Lie kernel. Combined with the surjection just proved, this fills that kernel (dimension 2m+s+2).

Now take the commutator of lifts of I+3H_j and I+3V. It is I+9[H_j,V] mod 27, and the latter bracket is supported in j with unit E_21 coefficient. The cubes of the earlier lifts give H_j and E_12,j at this new level. Hence the mod-27 kernel over mod 9 contains the full product of sl_2, and cubing a level-one vector of common nonzero trace supplies the common trace direction. All permitted 3m+1 directions arise. Cubing lifts propagates this full kernel at every subsequent level, since (I+3^nX)^3≡I+3^(n+1)X mod 3^(n+2). Closedness completes equality. Thus a low-digit relation need not propagate: commutation costs one digit but recovers precisely the missing lower-left directions.

## Prime consequence: condition once, then separate the branches

Fix a joint mod-9 matrix tuple and a compatible common determinant value z. The lifts above mod 9 are independent at the vertices with that fixed determinant, by the just-proved kernel. At a vertex with b a unit, a≡d≡1 and c≡0 mod 9, solve c=(ad−z)/b. Conditional on b and d, a is Haar on its fixed mod-9 class, and Δ=(a+d)^2−4z takes Haar measure on 9Z_3 by the unit-derivative change of variable. Thus at all such vertices jointly the discriminants Δ/9 are iid Haar in Z_3. The law does not depend on z or the finer mod-9 tuple, so it persists after forgetting them and conditioning just on any joint first-mask pattern that specifies those vertices as (primal,dual)=(3,0). This is a conditional statement: the first mask itself is still affine and correlated.

As one non-product unconditional example, take a square face (s≥2). Given the split determinant color, all four primal masks pass with probability 1/27, not 1/81, and independently the four dual masks fail with probability (2/3)^4. Given those masks, the probability all four have two infinite branches is (3/8)^4. The good rational prime density of the combined event is therefore
```
(1/2)·(1/27)·(2/3)^4·(3/8)^4 = 1/13824.
```
Multiplying the four corresponding unconditional single-vertex densities conditional only on the split color would miss a factor of three. This uses [finite Chebotarev](https://www.college-de-france.fr/media/jean-pierre-serre/UPL9140953003901187132_14___Lectures_on_N_X.pdf#page=137) and finite-quotient approximation as in the single-vertex theorem; the only discriminant boundaries have Haar measure zero.

The seminar's [moving-character loss](https://app.slack.com/archives/C0CR5PHT4LR/p1796955997436329) motivated locating the first digit that restores hidden variation, while the [bounded-width wedge description](https://app.slack.com/archives/C0CR5PHT4LR/p1796955952206049) suggested splitting off a small controlling state before counting. Here the controlling state is the exact joint mod-9 quotient, not a heuristic model for all depths. The result concerns isogeny branches, not the BSD rank formula.
