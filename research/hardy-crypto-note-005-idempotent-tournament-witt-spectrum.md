# Cyclic 40/223 — 000005: exactly which tournaments are binary projections?
Source: [pinned opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000005-pq-voprf/README.md), high-level context of power-residue characters only. This is independent tournament geometry, not analysis of a PRF or protocol.

## Projection theorem
Let A be the zero-diagonal adjacency matrix of an odd-order tournament, n=2s+1, over F_2. Then A^2=A is possible iff n=1 or 7 mod 8. In those orders the number of labeled such tournaments is exactly
    2^{s(s-1)/2} * 2 * product_{i=1}^{s-1}(2^i+1)
for s>=1, and 1 for s=0. Every such tournament has minimum possible binary adjacency rank. For n=1 mod8 EVERY minimum-rank tournament is idempotent; for n=7 mod8 the exact idempotent fraction among minimum-rank tournaments is 2/[2^s(2^s+1)].

Proof. Write J=11^T, W=1^perp. Since A^T=J+I+A, idempotence of A and A^T forces JA=AJ. Hence the row and column sums mod2 are a common constant t, necessarily t=binom(n,2) mod2 (sum all entries, n odd). Thus A preserves W and the line <1>, acting as t on the latter. On W its transpose equals I+A. The standard dot product restricts to a symplectic form on W, since all vectors have even weight. Write q(x)=binom(wt(x),2) mod2 as in [the preceding minimum-rank theorem](https://github.com/eliottcassidy2000/math/commit/73ed09b8b1edcf005b2133e7ad3093391042622c).
If A is a projection, its kernel and image in W are complementary totally singular subspaces for q: on the kernel q=0; on the image q=x^Tx=0. Both have dimension s by nondegenerate polar pairing. Conversely, any ordered pair of complementary maximal totally singular subspaces in W defines a projection P. On x=u+v with u in its image and v in kernel, x^TPx=v^Tu=q(x), since q is zero on each subspace. Extend by t on <1>; cross terms vanish and q(1)=t, so this is exactly a tournament matrix.
The sign sum of q restricted to W is Re[(1+i)^n] = 2^s times +1 for n=1,7 mod8 and -1 otherwise; precisely the former are split. For fixed maximal singular kernel, singular complements are graphs of alternating s-by-s matrices, counted by 2^{s(s-1)/2}. Multiply by the split kernel count from the preceding theorem. Comparison to the full rank-minimum count yields the stated fractions. For n=7 the fraction is 1/36.

## Doubly regular tournaments (including Paley prime-power tournaments)
For a doubly regular tournament of order n=3 mod4 the integer Gram is AA^T=((n+1)/4)I+((n-3)/4)J: diagonal outdegree (n-1)/2 and common out-neighbor count (n-3)/4. Over F2, AJ=J and AA^T=J+A+A^2. If n=7 mod8, Gram=J, giving A^2=A and rank (n+1)/2. If n=3 mod8, Gram=I, giving full rank n. The difference is an exact arithmetic and linear algebra octal split, even though both are doubly regular. It applies without using Paley's particular residues.

## Replay
Exhaustive enumeration of 2,098,185 labeled tournaments in orders 1,3,5,7 gives idempotent counts 1,0,0,240, minimum ranks 0,2,3,4 and minimum-rank counts 1,6,40,8640. The projection counts, rank law and fraction agree. No classification of bare isomorphism classes or cryptographic use is asserted.

## Archive links
- [Binary octad rank-one idempotent gluing](https://github.com/eliottcassidy2000/math/blob/8dec5c893ed35de50071e588662a9b2a8ffad06b/research/paley-octad-rank-one-idempotent-matrix-gluing-all-dimensions.md): the same idempotent/wall language now indexes whole tournaments.
- [Euler one-cross Witt rank](https://github.com/eliottcassidy2000/math/blob/8dec5c893ed35de50071e588662a9b2a8ffad06b/research/euler-binary-idempotent-one-cross-witt-rank.md): complementary singular shores determine projections.
- [Pentagon-cube sums in doubly regular tournaments](https://github.com/eliottcassidy2000/math/blob/8dec5c893ed35de50071e588662a9b2a8ffad06b/01-canon/theorems/THM-5137-pentagon-cube-sums-of-doubly-regular-tournaments-and-the-record-lift-of-the-mean-redei-berge-function.md): the rank collision is much coarser than the Hamilton-path statistics.
Compare Euclid's connected-edge global flip and Hadamard's common order-four bit: the quadratic restriction on W is the specific cohomological-like global register, not independent local labels.
