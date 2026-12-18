# Arbitrary tournament modules: the exact exterior invariant at every modulus

This extends the [transitive-module period theorem](https://github.com/eliottcassidy2000/math/blob/329cced745a5a3ebd28389856200cdde0dd6cd20/research/riemann-tournament-transitive-module-sharp-period-all-moduli.md) and [mod-8 proper-cycle register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-module-hamilton-mod8-proper-cycle-register.md).

For a module tournament M let P_j(M) count **unordered** covers of its vertices by j nonempty directed paths, including singleton paths. Put w_j = j!(j−1)!. For every positive modulus Q two modules M,N are interchangeable for Hamilton-path counts modulo Q in **every** marked tournament exterior if and only if
```
w_j (P_j(M)−P_j(N)) = 0 mod Q   for every j≥1.
```
This includes equality over the integers by replacing congruence with equality. More strongly, if j is the first failing coordinate, the smallest separating exterior has exactly **2j−2 vertices outside the module**, and a concrete matched-pair tournament attains it. Thus truncating the observer by size has an exact invariant, not just an upper bound on information.

## Proof

Fix a marked skeleton S and let A_j count its collapsed Hamilton traversals with j visits to the portal. Each of the j−1 excursions between consecutive visits starts at an out-neighbor and ends at an in-neighbor, so uses at least two distinct exterior vertices. Permuting those j−1 disjoint nonempty excursions freely leaves a valid collapsed traversal, hence (j−1)! divides A_j. Filling the ordered visits from an unordered j-path cover gives j! choices. Every full path has a unique collapse and cover, so
```
H(S[M]) = Σ_j A_j j! P_j(M).
```
When fewer than 2j−2 exterior vertices are available, no term at j or higher occurs and all earlier differences vanish modulo Q. At exactly 2j−2 use the matched-pair skeleton: j−1 out-neighbors O_i and j−1 in-neighbors I_i, with O_i→I_i for each matched pair and I_b→O_a for unmatched pairs. The same-group arcs can be arbitrary tournaments. Exactly j visits force all excursions to be the matched pairs in some order, so A_j=(j−1)! and there is no higher term. Its difference is precisely the first nonzero weighted coordinate modulo Q.

## Positive contraction dictionary

For a packing C of vertex-disjoint directed odd cycles of lengths at least three inside M, write c(C) for its cycle count and a(C)=|M|−Σ_{cycle in C} (length−1) for the number of remaining atoms after contraction. Include the empty packing. The [Grinberg–Stanley odd-cycle formula](https://arxiv.org/abs/2307.05569), applied inside every part of a j-set partition of M, gives
```
P_j(M) = Σ_C 2^c(C) { a(C) brace j }.
H(S[M]) = Σ_C 2^c(C) H(S[Transitive(a(C))]).
```
Indeed the j unordered path supports are a set partition. On each support replace the count of Hamilton paths by the sum of its odd-cycle packing weights. Rearranging, each pack is followed by choosing a j-partition of the contracted atoms, yielding the Stirling number of the second kind. This counts all routes, not only mod Q. By triangularity of the Stirling transform, the exact exterior profile and the polynomial Σ_C 2^c(C) z^a(C) determine each other, even for modules of different sizes. For several independently substituted modules, iterate the positive dictionary to obtain a product of their contraction weights.

For a fixed module size, mod 16 introduces no third independent coordinate beyond H(M) mod 16 and P_2(M) mod 8. Only weights 1,2,12 can survive mod 16. The packing formula gives P_2(M) mod 4 as {n brace 2} plus twice the parity of the nonspanning odd cycles. For P_3(M) mod 4 it gives {n brace 3} plus this same twice-parity term if n is odd, and no correction if n is even: {a brace 3} is odd precisely for odd a≥3, and all contracted sizes have parity n. Thus P_2 mod 8 already supplies the only nonconstant bit needed for P_3 mod 4. A singleton skeleton and a marked directed triangle suffice for the entire fixed-size mod-16 exterior comparison.

## Small check

Orient the upper-triangular edge i→j (i<j) when its successive bit is 1, and the reverse otherwise. On 5 vertices, masks 40 and 76 give the equal Hamilton-path count 15 and profiles (15,39,33,10,1) and (15,45,35,10,1). The marked directed triangle is the smallest possible separating exterior mod 8: its A_1=3 and A_2=1 yield counts 123 and 135. This reproduces the small discrepancy while locating it in the general exact observer theorem. This is a statement about substitution, not a proof of Chan–Pak or Gilbreath.
