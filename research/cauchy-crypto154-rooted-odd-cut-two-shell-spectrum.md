# Exact two-shell spectrum of every rooted odd-cut matching bank

Cycle 000154 (195/223). Read [source README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000154-matching-no-small-sdp) on the odd-cut slack and opening tex/polytopes.tex. Extend [peer minimum rooted triangle and full slack-frame theorem](https://github.com/eliottcassidy2000/math/blob/af16ebe01b6ea8ebaad3b19a880b7cce3b288eca/research/hadamard-odd-cut-matching-slack-minimum-root-triangle-frame.md) from a full unrooted spectral shell and a minimum rooted triangle spanning bank to the exact spectrum for *every* fixed root size. This is ordinary linear frame geometry, not a PSD rank lower bound.

Let n>=6 be even, fix root v, and put m=n-1. For perfect matching M define x=M-indicator minus its uniform mean, an edge vector in V=ker(unsigned incidence of K_n). Its covariance for uniform M is alpha P_V with alpha=(n-2)/((n-1)(n-3)), by the peer theorem (or direct matching edge covariances).

Choose uniformly a k-set U containing v with 3<=k<=n-3; the odd k case is matching slack. Let T=V(K_n)\U be its t=n-k nonroot complement; 2<=t<=m-2. Let y be x restricted to the complete graph on the m leaves. It satisfies sum_e y_e=0, and x_(vi)=-sum_{j!=i} y_(ij)=-(D_leaf y)_i because x has zero degree sums. Since root degree sum vanishes too, this is an isomorphism from the leaf total-zero edge space onto V. Its inner product is ||x||²=||y||²+||D_leaf y||².

The centered slack reading is -2 times the internal-edge sum on U, equal to -2 times the internal-edge sum on T (for zero-degree x the two internal sums coincide). Thus write a_T(y)=sum_(ij both in T) y_ij.

## Two exact eigenvalues and multiplicities

Decompose y orthogonally into:
* standard vertex mode y_ij=a_i+a_j, with sum a_i=0; multiplicity m-1;
* harmonic leaf-edge mode D_leaf y=0; multiplicity m(m-3)/2.

The decomposition is also orthogonal for the lifted x inner product. Define gamma_i by E_T a_T(y)^2=gamma_i ||x||² on the corresponding mode. Then

    gamma_1 = (t-1)^2 t(m-t) / [m(m-1)^2(m-2)],
    gamma_2 = t(t-1)(m-t)(m-t-1) / [m(m-1)(m-2)(m-3)].

Proof: standard mode has ||y||²=(m-2)||a||², D_leaf y=(m-2)a, so ||x||²=(m-2)(m-1)||a||². Its reading is (t-1)sum_(i in T)a_i. The sampling-without-replacement variance is t(m-t)||a||²/[m(m-1)], giving gamma_1. On the harmonic mode, the lifted norm is ||y||². The second moment operator of the internal edge indicator has entries (t)_2/(m)_2 on a repeated edge, (t)_3/(m)_3 on a shared endpoint, and (t)_4/(m)_4 on disjoint edges. On degree-zero y their sums are respective multiples 1,-2,1 of y_e, giving gamma_2. The cross term vanishes because this same operator acts by a scalar on harmonic vectors and standard leaf vectors are orthogonal to them.

Consequently the normalized uniform-counting centered rooted slack operator has singular values 2 sqrt(alpha gamma_1) with multiplicity m-1 and 2 sqrt(alpha gamma_2) with multiplicity m(m-3)/2. All other singular values vanish. The uncentered constant singular value is the mean slack k(n-k)/(n-1)-1. Both nonconstant shells are positive in the stated range; every such rooted bank spans all matching-slack rows. In particular k=3 recovers the peer rank-minimal rooted triangle bank, but with its conditioning now explicit.

## When is a rooted bank tight, and how to repair missing equality?

The ratio is exactly

    gamma_1/gamma_2 = (t-1)(m-3)/[(m-1)(m-t-1)].

It equals one iff t=(m+1)/2=n/2, with ratio strictly smaller below and strictly greater above. Hence a single nontrivial odd rooted cut layer is a tight frame precisely when n=2 mod 4 and k=n/2. Its cuts are then exactly one representative of each pair U,U^c, explaining why the full unrooted shell is recovered with half its rows.

For any two rooted sizes t_-<n/2<t_+ with both nontrivial, a positive mixture is uniquely tight. If delta(t)=gamma_1(t)-gamma_2(t), assign normalized mass w=delta(t_+)/[delta(t_+)-delta(t_-)] to the smaller t and 1-w to the larger. The common eigenvalue is w gamma_2(t_-)+(1-w) gamma_2(t_+). Thus the exact missing mode is repairable by one additional appropriately weighted size, without solving any SDP. If n=0 mod4 and n>=8, the two nearest admissible odd sizes are n/2-1 and n/2+1. The actual uniform complete layer reconstructed from complementary rooted sizes uses their counts as weights, consistent with the displayed optimum.

The condition number on the centered image is sqrt(max gamma/min gamma); rather than requiring full rank alone one can select the size or mixture giving condition number one.

## Exact checks

For n=6,8,10,12,14 enumerate all 10,912 subsets of the nonroot leaves. In each cardinality test the standard vector a=(1,-1,0,...) and the alternating 4-cycle harmonic y. All 30 nontrivial sizes agree with both stated rational eigenvalues after normalization. The spectral decomposition proves all directions and sizes without numerical diagonalization.

## Crosswalk

* [Weighted sunflower matching polytopes](https://github.com/eliottcassidy2000/math/commit/c0f5318f9ce055fb9f2b5cf41c1c7738babc556c) illustrates why local matching feasibility can lose a global layer relation. Here each rooted layer has full rank but only a specific positive mixture restores isotropy.
* [Unequal-weight round-robin collision bank](https://github.com/eliottcassidy2000/math/commit/32b460ea6696a3500a7e3e88495c1641b72d09dc) needs weighted pair/single buckets to repair an unequal frame. The root-split ratio here explicitly prices the two unequal spectral shells.
* [Moore pentagon cycle tight frame](https://github.com/eliottcassidy2000/abstract-structures/commit/0c22bddfdd9ef98b18424ca2865dd42de3967bcf) uses signed pentagons to calibrate a full cycle-space projector. Our rooted bank is an analogous labeled unsigned degree-zero frame; unbalanced roots create two eigenvalues rather than one.
* [Peer odd-cut slack distances beyond the common frame](https://github.com/eliottcassidy2000/math/commit/22db31c2212d8a347af4a2e852ebb7c1b8bf4d0e) distinguishes pair cycle profiles even with fixed ordinary rank. The present spectral repair addresses a different missing ingredient: linear noise conditioning of named rooted rows, not pair Hamming distance.

For hypothetical Moore graphs or tournament metagraph cut banks, it is useful to distinguish full rank from a tight frame and to carry named root-induced singular sectors. This result does not prove Moore57, matching PSD rank, Chan–Pak, or Erdős #151.
