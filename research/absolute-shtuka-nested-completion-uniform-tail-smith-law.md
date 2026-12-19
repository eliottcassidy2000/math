# Uniform weak depth gives an exact independent Smith tail

In [Gauss's locked completion module](./absolute-shtuka-nested-lattice-completion-obstruction-module.md), suppose the deep quotient is M=(R/π^L)^a and all weak coordinates enter at a common depth b, so B=π^bF with rank F=n. Take 0<b<L. A uniformly chosen optimal first completion gives a residual matrix D=C−π^bΦ, uniform in the coset of the marked matrix C modulo π^b, each of size a×n over R/π^L. The following makes the obstruction-length distribution explicit without enumerating subgroups.

Let r be the number of Smith valuations of C mod π^b that are strictly below b, and let those valuations be s_1,...,s_r. Then the Smith valuations of D below b are exactly those s_i. All remaining valuations are distributed as **b plus the Smith valuations of an independent uniform (a−r)×(n−r) matrix over R/π^(L−b)**. A zero entry at truncated depth L is understood to contribute zero length to the image. Consequently the excess locking cost has law
```
Σ_(i=1)^r (L−s_i) + length(image Z),
Z uniform (a−r) by (n−r) over R/π^(L−b).
```
The same ordered Smith list gives every partial-quota cost via the kernel as in Gauss's theorem. At b=0 one simply has the uniform model; at b≥L no residual randomness remains.

## Exact decoupling by integral pivot elimination

Apply fixed invertible row and column transformations lifting a Smith reduction modulo π^b. They carry the uniform matrix in the coset to a uniform matrix in the transformed coset. Its upper-left block is
```
A = diag(π^s_i) + π^b U
```
and the other three blocks are independently uniform multiples of π^b. Work with integral lifts, retaining the result modulo π^L. Factor A=Δ(I+Δ^(−1)π^b U), with Δ the displayed diagonal. The second factor is integral and invertible because b−s_i≥1. Thus A itself has the fixed Smith valuations s_i. Also A^(−1) times the upper-right block and the lower-left block times A^(−1) are integral, so invertible integral block operations reduce the full matrix to A and its Schur complement. The subtracted term in the latter is a multiple of π^(2b−max s_i), hence of π^b. Conditional on all three other blocks, the original lower-right block is uniform in the subgroup of multiples of π^b. Translating by the subtracted term preserves that uniform law. In particular the reduced lower-right matrix is independent of those blocks. Its valuations begin at b, after all fixed valuations. This proves the exact extension law.

## Finite-field rank recursion for the remaining law

For a uniform u×v matrix over R/π^h, first take the rank j of its mod-π matrix. With residue size q, that rank has probability
```
q^(−uv) ∏_(i=0)^(j−1) [(q^u−q^i)(q^v−q^i)/(q^j−q^i)].
```
This counts rank factorizations by full-column and full-row matrices modulo a change of basis in the j-dimensional image. Condition on its residue matrix, eliminate the j unit Smith pivots as above at b=1, and recurse on a uniform (u−j)×(v−j) matrix at precision h−1. The j unit directions contribute hj to the image length; the rest contribute precisely the image length of the reduced matrix. The process stops as soon as a dimension or precision is zero. Thus the complete distribution reduces to a recursion on two dimensions and remaining precision, not subgroup enumeration.

This is a random-completion result for uniform invariant factors of the deep quotient and equal weak entry depths. Unequal entry depths or a mixed deep quotient need not give a single uniform tail. The [marked residue return](./absolute-shtuka-completed-unramified-marked-section-exact-torsor.md) likewise separates a fixed initial obstruction from later uniform choices, in a semilinear rather than linear setting. The [fixed-bank prime upgrade](./gilbreath-wrong-sign-upgrade-penalty-actual-primes.md) uses literal containment rather than random residue matrices. The [two Smith depths and local zero lattices](./absolute-shtuka-two-smith-depths-simple-zero-lattices.md) concerns a different statistic of Smith data, not this repair distribution.
