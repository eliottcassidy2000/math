# A cyclic Ferrers code inside the binary lamp test

**PROVED, local field model.** Read [crypto-notes 000193, pinned](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000193-non-sofic-hyperbolic-group/README.md). It uses products of local low-degree polynomial codewords to test a lamp pattern in characteristic two. We compute exactly the entire binary mask kernel of that local moment test when the degree cutoff is dyadic. This does not audit the hyperbolic/nonsofic construction or replace its global covering argument.

Let q=2^m, 1≤r≤m, k=2^(m−r). A binary lamp mask f:F_q→F_2 is silent if sum_x f(x) g(x)h(x)=0 in F_q for every pair of polynomials g,h of degree<k. Since their products span all monomials of degrees 0..2k−2, silence is exactly vanishing of those moments.

## Exact dimension and a cyclic forbidden-pattern rule

For r=1 the dimension of the silent-mask space is 1: only empty or full masks. For r≥2 the binary dimension equals the number of m-bit circular words e which either
* have weight ≤r−1, or
* have no run of r−1 consecutive ones (including across the seam).

In particular for r=2 the dimension is m+1; the masks are precisely affine linear Boolean functions on F_q. For r=3 it is L_m+m, where L_m is the Lucas number counting independent sets in the m-cycle (m≥3). The added m words are the adjacent pairs missing from the cyclic Zeckendorf register. At m=7 the dimension is 29+7=36; at m=8, 47+8=55. These are actual binary dimensions, not a numerological identification.

Proof: interpolate f uniquely as sum_{e=0}^{q−1} c_e x^e. The power sums of F_q are 0 except at positive multiples of q−1, when they are 1. (At exponent 0 the sum is q=0.) For j=0..2k−2, vanishing means exactly c_(q−1−j)=0: no other positive multiple of q−1 can arise in that range. Because f²=f, coefficients at 0 and q−1 belong to F_2; positive nonterminal exponents are permuted by doubling modulo q−1, with coefficients squared. Doubling rotates m-bit words, and on an orbit of size l the coefficient has 2^l possible values, contributing l binary degrees of freedom if no orbit member is killed, otherwise zero. The forbidden exponent interval q−1−(2k−2)..q−1 consists of binary words beginning with r−1 ones and having at least one further one. Rotating produces exactly the circular forbidden pattern stated above. Constant exponent 0 is never killed. This also proves the r=1 case directly. For r=2 only constant and individual powers of two remain, yielding exactly b+Tr(ax). For r=3 the forbidden pattern is an adjacent pair plus at least one more one, so the allowed set is the independent sets and the m adjacent pairs.

## Sharp nonzero support and a local repair bound

Every nonzero silent mask has weight ≥2k: on s≤2k−1 distinct sites, the first s moments form an invertible Vandermonde matrix. Equality is attained on every translate of every additive subspace of dimension log2(2k). Indeed for x=a+sum t_i b_i and t_i∈F_2, the function x^j is a product of popcount(j) affine linear functions of the t_i, by Frobenius. For 0≤j≤2k−2 the degree is <log2(2k), and summing over all t_i kills it.

Consequently an initial mask S of s<2k lights needs at least min(s,2k−s) bit toggles to reach any silent mask: either all s are removed, or the new nonempty mask has ≥2k lights. This lower bound is attained if S lies in a 2k-element affine subspace, by deleting S or filling out that subspace. At r=2 all nontrivial silent masks are affine hyperplanes (size q/2), in addition to empty and full. For arbitrary S, the exact distance is then min(s,q−s,min_H |S △ H|), with H running over affine hyperplanes. This is a restriction on independent local mask changes, not on the physical edge-switch moves of the original complex.

## Archive bridges

* [Cyclic Zeckendorf–Gilbreath transfer](../05-knowledge/results/gilbreath_cyclic_zeckendorf_trace_compressed_fiber_transfer_erdos_20261212.md): the circular no-adjacent-ones guard appears here literally in the exponent register, plus m exceptional adjacent pairs. Its rank count does not assert prime-gap realizability.
* [P-ary clipped Pascal decimation](gauss-gilbreath-p-ary-clipped-pascal-rank-jump.md): digit decomposition and Vandermonde independence are what turn the moment geometry into exact rank information.
* [Snub-cube parity necklace/Golay clock](hardy-snub-cube-parity-necklace-rule90-golay-clock.md): cyclic orbit ownership retains distinctions lost by scalar periods; here each rotation orbit contributes its full length or zero, not one bit.
* Peer [Rule30 complete prefix theorem](https://github.com/eliottcassidy2000/math/commit/58218ba2d93810db06cfe2339d916d5d22e957e2) plus Shannon's weight-4 quartet result: both the exact observable rank and the minimum support matter, and are separate invariants. Here the local silent code's minimum support is exactly 2k; the r=3 dimension is Lucas plus adjacent pairs rather than a power of two.

Exact replay: direct binary row elimination of all field-valued moment equations, m=3..8 and r=1..m (33 parameter sets); every predicted dimension agrees, and for each a 2k-point additive subspace attains minimum support. For m=8 the dimensions at r=1..8 are 1,9,55,139,199,231,247,255. No claims about global group actions, absolute shtuka, Fermat primes or Gilbreath follow from this local computation.