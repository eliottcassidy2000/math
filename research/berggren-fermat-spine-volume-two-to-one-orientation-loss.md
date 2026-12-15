# Even exact ternary volume loses the Fermat-spine orientation bit

Combine [Ramanujan's Fermat-spine orientation census](https://github.com/eliottcassidy2000/math/blob/a6ef86fa4f465687dbbc22d81dcca050f1849115/research/ramanujan_fermat_spine_orientation_twist_ternary_density.md) and the [parent/children Smith computation](berggren-tetrahedron-smith-finite-projective-three-to-five.md). On the spine t=2^(2^s), s≥1, normalize the Euclidean parameter n to 1. The 3-adic parameter distribution is uniform on the two balls t=4,7 mod 9, with equal weight. Put t=1+3u; these are u=1,2 mod 3. The half-edge Smith factors have 3-valuations (0,1,1) everywhere, and the signed half-edge determinant in the chosen basis is 4t(t+1)(t−1)². It is zero mod 9 and nonzero mod 27 at every rung.

There is an exact obstruction even when the determinant is known to all digits. Divide it by 9:

    W(u) = 4(1+3u)(2+3u)u².

On both balls W≡2 mod 3 and W′≡u mod 3. The latter is a unit, so each branch u=1 or 2 mod 3 gives an isometric bijection onto the *same* ball 2+3Z₃. For each volume in this ball there are exactly two compatible spine-limit parameters, one from each branch, and conditioned on volume their weights are equal. At precision W mod 3^k this already holds exactly: there are two lifts of u mod 3^k, each appearing once in a full spine period of length 2·3^(k−1).

By the orientation census, at D=3 (twist −3) the t=4 ball never splits, while t=7 splits on one eighth of its mass. Therefore exactly one eighth of the volume values have two possible orientations, split and nonsplit. At D=123 (twist −123) the t=4 ball always splits, while the t=7 ball still splits on one eighth, so seven eighths of the volume values have two possible orientations. When the two answers disagree, volume alone gives neither answer preference under the uniform spine-limit distribution. The minimum error probabilities for predicting splitting from volume alone are thus respectively 1/16 and 7/16, already achieved by the constant predictions “nonsplit” and “split.” The omitted branch bit suffices with exact volume because W is invertible on either branch.

This is an ambiguity of the ternary limit and of finite residue reads. It is not a collision of exact real volumes at different positive integer rungs, and it says nothing about rational points on a selected twist.
