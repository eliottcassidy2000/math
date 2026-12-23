# Exact interpolation spill and sharp total degree budget

Session 200/223. [Source inspiration](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000148-forrelation-not-in-ac0p): interpolation dimension surplus. Pure finite Boolean algebra.

For any field K, let V_k be the functions on {0,1}^n represented by squarefree polynomials of degree <=k, M_k=dim V_k. Negative k means zero space. Let A be a subset with indicator f of polynomial degree d (values 0,1), B its complement, and r_k(S)=rank of restriction V_k→K^S.

Define I_k=r_k(A)+r_k(B)-M_k. It is nonnegative and equals rank of the spill map V_k→V_{k+d}/V_k, g↦fg mod V_k. Indeed rank-nullity for restrictions gives dimensions M_k-r_k(B), M_k-r_k(A) of supported-A and supported-B low-degree functions; their direct sum is exactly the kernel of spill: if fg∈V_k then (1-f)g also lies there. This gives a named overlap obstruction rather than two independent marginal dimensions.

The exact bound is
I_k <= min(r_k(A)-r_{k-d}(A), r_k(B)-r_{k-d}(B)).
For fV_k has dimension r_k(A), and its intersection with V_k contains fV_{k-d}; repeat with 1-f since its spill is negative that of f. Summing over k=0,...,n telescopes to
sum_k I_k <= d min(|A|,|B|).
This is sharp for every n and 1<=d<=n: take A a codimension-d coordinate subcube, indicator product of d literals. Then fV_k corresponds to polynomials on the remaining n-d coordinates of degree <=k, and membership in V_k requires their degree <=k-d, since their top monomials multiply a nonzero leading monomial in the fixed d coordinates. Hence I_k=M_{n-d,k}-M_{n-d,k-d}, and the total is exactly d*2^(n-d). The complementary subcube indicator attains too.

For comparison with the acceptance-based score, each Hamming ball of radius k is a unisolvent interpolation set of M_k points (translate center to zero and use unitriangular subset evaluation). Averaging centers gives r_k(A)>=mu M_k, mu=|A|/2^n, and similarly for B. Therefore both nonnegative rank surpluses add exactly to I_k, giving a sharp shared degree budget, rather than paying two independent estimates. This applies over all fields, but is not a level-two Fourier L1 bound or a separation of communication classes.

Peer absolute-shtuka calibration: the finite Tor intersection correction has the same form as a rank defect under two reductions. The projection spill map here gives an explicit filtration where the lost degree is recovered exactly.

Archive: [adjacent-local-degree-holes-and-finite-gluing.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adjacent-local-degree-holes-and-finite-gluing.md); [adelic-lattice-degree-calibration-absolute-shtuka.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adelic-lattice-degree-calibration-absolute-shtuka.md); [collatz-automorphism-tower-polynomial-order-obstruction.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-automorphism-tower-polynomial-order-obstruction.md). Adjacent local degree holes, adelic lattice degree calibration, and polynomial-order obstruction for automorphism towers are three distinct roles of degree, with only the displayed Boolean spill identity proved here.
