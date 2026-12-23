# Uniform rank-separated matrix shifts: independent nullities and growing-bank extensions

2026-12-23. Extends Cauchy's three-subspace passport and the peer five-leg fixed-deck entropy/Fourier discussion. Fix q. Let T_1,...,T_k be arbitrary fixed n-square matrices over F_q, and U uniform among all n-square matrices. Put h_i=dim ker(U-T_i), D=min_{i≠j} rank(T_i-T_j). No assumption of commutation, irreducibility, or simultaneous scalar realization.

**Theorem.** For fixed k, as both n and D tend to infinity, the joint distribution's Gaussian-binomial factorial moments tend to those of independent ordinary uniform-matrix nullities. In particular

Pr(all U-T_i invertible) -> P_q^k,   P_q=prod_{j≥1}(1-q^{-j}),

uniformly over the choice of the shifts. More generally if D≥δn for fixed δ>0 and k=o(sqrt(n/log(n+2))), then the same probability is (1+o(1))P_q^k uniformly. Thus every bank of that size with pairwise invertible differences admits an extra complementary graph chart for large n. In the fixed k statement D may grow arbitrarily slowly. The uniform result is stronger than average compatibility of a random quartet: no atypical fourth mark can evade it in high dimension.

## Exact controlled moment via minimal relation circuit

Use [a b]_q for a Gaussian binomial, g_r=|GL_r(F_q)| (g_0=1). Let r_i≥0 and R=sum r_i. Count ordered bases of r_i-dimensional chosen subspaces W_i≤ker(U-T_i), divide by Πg_{r_i}.

The ordered column bank is X:F_q^R→F_q^n, block i of r_i columns. A given X with exact relation space L=ker X, s=dim L, is individually rank-r_i on every block. The equation U X on block i has prescribed value T_i X on that block. If consistent it constrains U on R-s independent directions and hence occurs with probability q^{-n(R-s)}.

If s=0 all choices are consistent. They contribute exactly

  Π_{j=0}^{R-1}(1-q^{j-n}) / Π_i g_{r_i}

for R≤n. Now fix L≠0 with no nonzero per-block relation (otherwise no bases exist). Choose a nonzero relation l∈L supported on the smallest possible number of blocks. Write l=sum l_i. In F_q^R/L let w_i be the image of l_i on the nonzero blocks. All w_i are nonzero. Their sole dependence (up to scalar) is sum w_i=0: any other dependence can be combined with this one to cancel at least one coefficient and yield a nonzero relation on fewer blocks, contradicting minimality. Thus if j is any of these blocks, the other w_i are independent. The consistency condition on l is

  sum_{i≠j}(T_i-T_j) X(w_i)=0.

For an arbitrary map of the quotient F_q^R/L into F_q^n, the X(w_i) for i≠j can be varied independently. This one equation has rank at least D. Consequently at most q^{n(R-s)-D} maps of that quotient obey it, even before the other consistency equations or injectivity are imposed. Each consistent injective quotient map has probability q^{-n(R-s)}. The entire contribution for this L is at most q^{-D}/Πg_{r_i}. This is the crucial extra penalty: the ordinary relation may erase R-s instead of R coordinates, but its transported relation costs D more directions. This proof also allows singular differences when their ranks tend to infinity.

There are at most (R+1)P_q^{-1} q^{R²/4} subspaces of F_q^R, by Gaussian binomial bounds. Combining the two cases proves, for R≤n,

  | E Π_i [h_i r_i]_q - 1/Π_i g_{r_i} |
  ≤ [ q^{R-n}/(q-1) + (R+1) P_q^{-1} q^{R²/4-D} ] / Π_i g_{r_i}.

(No nonzero L contributes when the only nonzero r_i is on one block.) The formula gives uniform factorization of every fixed moment and is quantitative even as k grows.

## Invertibility by signed upper/lower truncation

Define S_b(h)=Σ_{r=0}^b (-1)^r q^{r(r-1)/2}[h r]_q. For h=0 it is 1; for 0<h≤b it is 0; for h>b it equals (-1)^b q^{b(b+1)/2}[h-1 b]_q, by Gaussian Pascal induction. In particular S_{2a}≥1[h=0]≥S_{2a-1}. Let A_i=S_K(h_i), B_i=S_{K-1}(h_i) for K positive even. A_i≥0, A_i-B_i≥0. Pointwise

  Π A_i - Σ_i (A_i-B_i) Π_{j≠i} A_j ≤ Π 1[h_i=0] ≤ Π A_i.

The lower inequality follows by telescoping the difference between the two nonnegative products and bounding each lost factor by A_i-B_i. Expected values of all these expressions are governed by the moment bound. For fixed K,k, their limiting values are M_K^k and M_K^k-k b_K M_K^{k-1}, where

  M_K=Σ_{r=0}^K (-1)^r q^{r(r-1)/2}/g_r,
  b_K=q^{K(K-1)/2}/g_K ≤P_q^{-1}q^{-K(K+1)/2}.

M_K→P_q. Indeed for a single uniform n-square matrix, the same alternating identity, its exact direct moments, and its elementary invertibility probability Π_{j=1}^n(1-q^{-j}) squeeze the limit. Taking K→∞ after n,D proves the fixed-bank assertion.

For the growing-bank assertion choose an even K=O(sqrt(log(k+2))) with k b_K→0 (if k stays bounded instead take K→∞ slowly). The absolute coefficient mass after including the factors 1/g_r is at most C_q^k, where C_q=Σ_{r≥0}q^{r(r-1)/2}/g_r<∞. For every term R≤kK, so the error in the two truncation bounds is at most

  (k+1) C_q^k [ q^{kK-n}/(q-1) + (kK+1)P_q^{-1}q^{(kK)²/4-D} ].

If k=o(sqrt(n/log(n+2))) and D≥δn, this is q^{-Ω(n)} C_q^k times a subexponential factor, hence o(P_q^k). The alternating tail |M_K-P_q|≤b_K (or the next term), so M_K^k/P_q^k→1 and the correction k b_K/M_K→0. This proves the uniform relative asymptotic.

## Consequences for actual four-card resources

For any fixed complementary fourth leg T (T,T-I invertible), set shifts 0,I,T. Uniformly in T, the proportion of fifth marks U with U,U-I,U-T invertible tends to P_q³. If T chosen irreducible, its centralizer in GL_n has size q^n-1. Therefore there are Ω_q(q^{n²-n}) named five-leg types with that SAME fourth leg. Each remaining four-card operator has at most C'_q q^n similarity classes: the matrix-class series Π_{j≥1}(1-qz^j)^(-1) gives the bound by separating j=1 and evaluating the other nonnegative factors at 1/q. Four reports yield at most (C'_q q^n)^4 decks. A single fixed deck thus contains Ω_q(q^{n²-5n}) types, the optimal leading exponent 1 since U has only n² coordinates. The peer Fourier graph argument independently supplies the same exponent globally; the present route yields uniform compatibility of every fixed rank-separated bank and a growing-bank extension theorem, not merely the average exponent. Adaptive single similarity-class probes consequently require n-O_q(1) observations in some fibre.

## Source crosswalk

- [Three-subspace complementarity passport](https://github.com/eliottcassidy2000/math/commit/a9022ab13772396d6a6122f4339c1e08b3e89b55): a mixed relation not detected by individual overlaps is exactly what is stratified here; the minimal circuit gives a new universal penalty D without needing a normal form for all k-subspace configurations.
- [Affine deletion and compound rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-deletion-kernel-and-compound-rank.md): the old kernel avoids cross differences in a fixed finite Gilbreath tape. Here one relation's transformed difference has an entire rank-D image, paying the correct statistical penalty rather than relying on its support alone.
- [Binomial Frobenius shortest-cycle mark loss](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binomial-frobenius-shortest-cycle-and-mark-loss.md): first noncentral extension selects a missing return despite aggregate data. Here first support-minimal relation suffices to veto statistical degeneracy, without reading the whole relation lattice.
- [Berggren tetrahedron local/global orientation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-tetrahedron-local-but-not-global-child-orientation.md): local marginals can agree without global gluing; the current theorem identifies the regime of linear random observers where simultaneous compatibility really does approach independent marginals. It does not transfer rational-point existence, prime adjacency, Collatz descent or absolute shtuka automatically.

All conclusions are finite-field linear algebra and asymptotics proved above; unrestricted Erdős, Gilbreath, and absolute shtuka remain open.
