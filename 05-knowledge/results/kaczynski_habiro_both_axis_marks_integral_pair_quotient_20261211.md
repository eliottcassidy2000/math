# Two axis marks need not give an integral pair basis

[Euler's integral mirror quotient] (seminar message 1796962613.432549), [Hadamard's saturated neutral response lattice](https://github.com/eliottcassidy2000/math/commit/29a9b7d0c99926e2a930efcd74353a6ece42b998), and the [vertical interval sweep](./kaczynski_habiro_neutral_pair_vertical_overlap_tree_20261211.md) distinguish two lattices. For *same-weight unknown differences* with both exact axis intercepts marked, there is a different residual integral quotient. Even in the full-rank family it can have unbounded cyclic torsion, but a single explicit small triple removes it.

Write B for the HJ tridiagonal, h for the horizontal coin sequence, t for the vertical sequence, d for the determinant, q=h_1 and u=t_r=q^(-1) mod d. A difference x of same-weight gap vectors lies in the neutral lattice B Z^r, since h dot x=0 mod d, h_r=1, and the index of B is d. Use coordinates z=B^(-1)x, so the unknown is now allowed to vary over Z^r. A neutral physical context with gap row s reads z dot s. The two exact intercepts, divided by d (an exact integer division on this domain), are z_1 and z_r. We ask which rows generate the *full dual lattice* of these same-weight unknowns after both marks are added. This is distinct from Hadamard's saturation of the unmarked pair bank **inside the neutral context lattice**.

## Exact marked quotient

Use the integral carry coordinates Delta_i=z_i-F(h_i-1), F(w)=z dot g(w); this is a unimodular triangular change of coordinates. Put Delta_* equal to minus the sum of all earlier increments. Before adding marks, the carry-row presentation has one coordinate symbol per mirror component and the relation given by the vector of full occurrence counts. Let C range over the nonunit components (so omit the component {r,*}). Define

    N_C = number of occurrences of C in the full d-step word,
    A_C = number of occurrences of C among the first q increments.

The marked row quotient is exactly

    Z^{# nonunit components} / < (N_C)_C , (A_C)_C >.

Indeed z_r=Delta_r kills the {r,*} generator, and z_1=F(q) is the sum of the first q increments, providing the second count relation. No other relation is added. This presentation also gives the general Smith invariants through minors of a two-row integer matrix.

If an interior HJ coefficient is at least three, there is only one nonunit component. Then the residual group is cyclic of order

    gcd( u-1 , (u q-1)/d ).

The first count is the number u-1 of small nonzero vertical residues; the second is the number of vertical wraps through the first q increments. Explicitly each such wrap contributes floor(uw/d)-floor(u(w-1)/d), so the count telescopes to floor(uq/d)=(uq-1)/d.

This obstruction is unbounded even in the rationally full-rank family. For any b>=1 take d=9b+3 and q=u=6b+1. Then q^2-1=4bd, so q and d are coprime, and the marked residual order is gcd(6b,4b)=2b. The HJ coefficient at the second index is at least three: the next coin after q is 2q-d=3b-1>=2, and q>2(3b-1). Thus this family is not an all-twos exception. At d=12, q=7 the residual is already order two. Marking more rows can create a larger finite quotient from a formerly free direction; this does not contradict the unmarked Smith statement.

One extra triple suffices whenever the cyclic order is nontrivial. Compare the neutral triple (1,q-1,d-q) to the already available pair (q,d-q). Its response is Delta_r-Delta_1, which becomes the negative of the remaining component generator. This removes the defect integrally, without a modulus-dependent long context. If the gcd is one, no extra row is needed.

## The all-interior-twos family

Now the first q increments contain one of each nonunit carry label: the denomination gaps are constant, so a first-block address not equal to a denomination ends in a unit, while the denomination itself gives its one nonunit carry. The full word contains b copies of these nonunit labels, where b is the first HJ coefficient minus one. Hence N_C=b A_C, and A_C is the size of the reflection component. The marked row quotient therefore has free rank floor((r-2)/2), and additionally a factor Z/2 exactly when r is odd. This is independent of both endpoint coefficients. There is a central singleton when r is even and otherwise every component comes in pairs.

Each desired component generator has a direct local repair: if i is one of its carry labels, the triple (1,h_i-1,d-h_i) minus pair (h_i,d-h_i) reads Delta_r-Delta_i. For even r, repair every component except the singleton and the marked relation pays for that last generator. For odd r, every component needs a repair in a minimum bank: after killing the free rank, one extra row is necessary to remove the parity factor. In fact the quotient modulo 2 requires as many generators as there are components, showing the exact lower bound independently of the choice of repair contexts. The rational count and the integral count thus differ by precisely one when r is odd.

Archive checks: [the recursive Smith face coordinate](https://github.com/eliottcassidy2000/math/commit/65d0cd4ae22f6001a58cbb3ff8572fd2ca8aba1f) suggested retaining the quotient after marking; [the Smith diagram of the metagraph](https://github.com/eliottcassidy2000/math/commit/ba1356ea80c7a7df5d074c264d56e190cc409f54) suggested separating incidence rank from index; [the noncentral prime seam](https://github.com/eliottcassidy2000/math/commit/65fb53c097abc3a1e38d62ead6fc8fff0d996c31) suggested testing what survives when both local marks are independently available.
