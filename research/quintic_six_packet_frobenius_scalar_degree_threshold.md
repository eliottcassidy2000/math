# Degree three is the first universal scalar Frobenius test on the six quintic packets

[The six unordered pentagon-pair packets](https://github.com/eliottcassidy2000/math/commit/7889ead11ebc83122cfa9fc4c3d4f495bf1d4b07) are the six Sylow-5 subgroups of \(S_5\). Their stabilizer is the affine group \(F_{20}=C_5\rtimes C_4\). This is the group action behind [Dummit's solvable-quintic sextic](https://site.uvm.edu/ddummit/files/2021/04/Solving_Solvable_Quintics__Math_Comp_57_no195_1991__pp_387_401.pdf). It gives an exact minimal-degree prime statistic: **no polynomial of degree at most two in the fixed-packet count distinguishes all irreducible quintic Galois types**, but one cubic suffices. The weaker question “solvable or not?” needs only a linear statistic.

## Fixed-packet character

Let \(F(g)\) be the number of packets fixed by \(g\in S_5\). In a permutation action on cosets of H, this is \(|C_G(g)|\,|g^G\cap H|/|H|\), by counting coset representatives. An affine map on five points is the identity, a nontrivial translation (a five-cycle), a map with multiplier −1 (four points in two transpositions), or a map with a primitive order-four multiplier (one four-cycle). There are respectively 1,4,5,10 such elements in \(F_{20}\). In \(S_5\) the corresponding conjugacy classes have sizes 1,24,15,30. Thus \(F\) takes values 6,1,2,2 on those classes and zero on every other class. In particular a 3-cycle has no fixed packet; the golden quintic's affine group has no such element.

The possible transitive groups of degree five are \(C_5,D_{10},F_{20},A_5,S_5\). For a short derivation note that a transitive group has order divisible by 5, so its intersection with \(A_5\) also does. By simplicity and low-index coset actions, the only proper orders divisible by five in \(A_5\) are 5 and 10; the latter subgroup normalizes its Sylow 5 and is dihedral. If an odd permutation enlarges one of the proper groups, it must still normalize its characteristic Sylow 5 and hence lie in \(F_{20}\). The only index-two subgroup of \(F_{20}\) is even: the affine multiplier group is cyclic of order four, translations lie in the commutator and are even, and the square multiplier is even. Thus the enlargement case is \(F_{20}\), or \(S_5\) when the even intersection already equals \(A_5\).

Uniform group means are therefore:

| G | mean F | mean F² | mean F³ | mean F(F−1)(F−2) |
|---|---:|---:|---:|---:|
| C₅ | 2 | 8 | 44 | 24 |
| D₁₀ | 2 | 6 | 26 | 12 |
| F₂₀ | 2 | 5 | 17 | 6 |
| A₅ | 1 | 2 | 6 | 2 |
| S₅ | 1 | 2 | 5 | 1 |

For an irreducible quintic over Q the means are also the limiting prime means at the unramified Frobenius classes by Chebotarev. In the solvable cases the global fixed packet and the transitive complementary five-set give mean two; in the nonsolvable cases the six packets form a single orbit, giving one. In particular the golden quintic \(D_5(X)-3\) has mean two in this single scalar; the perfect five-sheet \(A_5\) model has mean one. This comparison is a finite observer statement and does not equate a topological exterior with a number field.

## The degree threshold

Both \(A_5\) and \(S_5\) have the same mean of every polynomial in F of degree at most two, so no one such polynomial, nor any bank of them, can separate those two groups through their means. The cubic \(F(F-1)(F-2)\) is zero except at identity, where its value is \(6\cdot5\cdot4=120\). Its mean is precisely \(120/|G|\), separating all five types. Equivalently the \(S_5\) action on **ordered triples of distinct packets** is free and transitive: there are 120 triples and a nonidentity cannot fix three packets. Ordered pairs are not enough; their pointwise stabilizers can have order four in \(S_5\).

This is a literal distinction between labels that recognize a five-cycle and labels enough to retain a three-packet frame. It also states what a Chan–Pak analogy must not infer: the three-packet frame detects the identity Frobenius class but constructs no additional Hamilton paths. The [five finite p/7p pairs](https://github.com/eliottcassidy2000/math/commit/d72bbf49b2292bc2b9bd80a458663aed708840de) supply that separate combinatorial certificate for their realized counts.
