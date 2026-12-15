# Exact best lift height under a full-rank common modulus

The [named-kernel covering radius](https://github.com/eliottcassidy2000/math/blob/513cdf1a48cb2f0288b80c6214c89943bfd2e416/research/marked-global-frame-height-covering-radius-and-identical-local-smith.md) is not determined by local Smith factors for a fixed chart. A different question is: **among all permitted choices of linear reads with the same abstract quotient**, what is the smallest possible worst lift height? This has an exact modulus reduction, and solves every quotient with at most two generators in dimension two.

For a finite abelian quotient G of Z^d let B(G,d) be the least positive integer B for which some surjection maps the integer box {0,...,B−1}^d onto G. Translating a box does not affect surjectivity, so the best centered integer radius is ceil((B−1)/2). If G has d invariant factors all divisible by m, then
    B(G,d) = m B(mG,d).

## Lower bound by the thinnest residue cell

For any surjection φ, the induced map (Z/m)^d→G/mG is an isomorphism. Every G/mG coset therefore comes from exactly one input residue vector modulo m. There is such a vector with floor(B/m) representatives in each coordinate of the box. For the corresponding target coset the representatives form a translate of m times an ordinary box of that shorter side; on this smaller box the induced map is z↦mφ(z) into mG. If the full box covers G, the smaller one must cover mG in its coset, giving the claim's lower bound.

## Lift an optimal read without losing its orientation after multiplication

Write G=∏ Z/(m n_i) and identify mG with ∏ Z/n_i. Given an optimal surjection ψ:Z^d→mG, lift its columns to elements of G under multiplication by m. For any prime p|m, the coordinate rows with p|n_i are fixed modulo p by ψ and are independent there, since ψ surjects modulo p on mG. In the other rows the lift can take arbitrary entries modulo p (the step n_i is invertible there). Complete to an invertible d-by-d residue matrix by choosing those rows, and use CRT to make these choices simultaneously at all primes dividing m. This gives φ with mφ=ψ and an isomorphism modulo m. Since its image contains mG and surjects onto G/mG, it is a surjection. In a box of side m B(mG,d), each residue cell has exactly B(mG,d) choices per coordinate, so ψ covers the corresponding target coset. This proves attainment.

For G cyclic of order n, the answer is B=ceil(n^(1/d)): volume gives the lower bound and base-B powers read a consecutive interval of B^d integers. In particular
    G=(Z/m)^(d−1) × Z/(mn)  ⇒  B=m ceil(n^(1/d)).
The optimal orientation can be written directly: read the first d−1 coordinates mod m and read x_d+Σ_(i<d) b^i x_i mod mn, with b=ceil(n^(1/d)). After fixing the coordinate residues the last read reduces to a base-b enumeration of the remaining digit in Z/n. For d=2 this covers every pair of invariant factors, including m=1.

For example Z/2 × Z/4 in two marked integer coordinates has **best worst radius 2**, although a radius-one box has nine points for eight targets. One of its mod-2 cells contains just one point and must cover a two-point target coset. Z/8 at the same index instead has best radius 1. As in the fixed-chart result, this is an exact linear last-column model; redesigning the read directions is an explicitly separate permission, not a proposed change of the marked Lean data.
