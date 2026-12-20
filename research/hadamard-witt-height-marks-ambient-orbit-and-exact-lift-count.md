# Named Witt height marks determine the finite ambient orbit, with exact lift counts

[Gauss's quotient marks](https://github.com/eliottcassidy2000/math/blob/92d0d6c782c9b64bf7a5d5469b8ec318da0c8add/research/gauss-witt-ambient-quotient-height-marks.md) recover H∩p^kG for every k in a finite abelian p-group G. If the entire source H is named, this actually reconstructs its embedding **up to an ambient automorphism**. Indeed two embeddings with the same kernel flags induce a height-preserving isomorphism of the image subgroups, and the classical height-extension theorem extends that specific isomorphism. See [Paul Hill, Corollary 1](https://publi.math.unideb.hu/paper/127/download/10_5486_PMD_1993_1286.pdf#page=6). This is not uniqueness of an ambient matrix or a Frobenius-equivariant gluing statement.

## How many ambient identifications?

Let Q=G/H. For each e for which G has an order-p^e cyclic summand define
```
V_e = Q/(pQ + Q[p^(e−1)]),
r_e = dim_(F_p) im(G[p^e] → Q → V_e).
```
For any height-preserving comparison between two named images, the number of ambient automorphisms implementing it is
```
|Hom(Q,G)| · ∏_e ∏_(j=1)^r_e (1−p^(−j)).
```
Otherwise there are no lifts. Here Q[p^0]=0. For example in G=C_(p²) ⊕ C_p, the height-one order-p subgroup has p³(p−1) pointwise fixes; the named direct summand of order p has p²(p−1).

Proof. Whenever there is one lift, the set of lifts is a torsor for the pointwise stabilizer of H. Its members are Id+f with f factoring through Q and Id+f invertible. Split G by exact cyclic exponent. Modulo p every endomorphism matrix is block triangular because maps from shorter cyclic generators to longer ones reduce to zero in the target top digit. Invertibility is therefore equivalent to invertibility of each exact-height diagonal block (and invertibility mod p implies surjectivity over the finite group).

Take one row of the exponent-e diagonal block of f. Reductions mod p of Hom(Q,C_(p^e)) are exactly the full dual of V_e, as seen on cyclic summands of Q. Thus its attainable row space has dimension r_e: images in V_e of shorter generators vanish, and contributions from longer summands inside G[p^e] are divisible by p. The exact-exponent generators therefore give precisely the image defining r_e. The rows vary independently and uniformly, because outputs into each cyclic factor are separate Hom coordinates. Consequently within a square block of size m_e, a uniform f fixes pointwise the annihilator of that row space (of dimension m_e−r_e), and is otherwise a uniform linear map into the block. In a basis adapted to this annihilator, Id+f is invertible exactly when its induced r_e×r_e map is invertible. That has probability ∏_(j=1)^r_e(1−p^(-j)). Multiplying over exponents proves the formula.

So there are three distinct tasks: recover the finite ambient orbit (the height marks suffice), select one physical lift (the stabilizer measures the remaining ambiguity), and impose the arithmetic/Frobenius comparison (not addressed by the formula).
