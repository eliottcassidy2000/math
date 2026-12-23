# Unaligned Pascal guarded seed process: full marked Poisson limit

This closes the higher-order step in Shannon's [exact clump decomposition](https://github.com/eliottcassidy2000/math/commit/048cf29589ffa92a60409930e1daa09e7edf0a3a). In the finite fair-bit Pascal array, with L→∞ and N²2^(-L)/2→λ∈(0,∞), the full unaligned zero-window count has the conjectured compound Poisson limit. The key is a three-coordinate rank/geometry bound; the possible higher-order linear dependencies do not require pairwise independence to imply global independence.

Use Shannon's notation: a fixed interior guarded seed event of mark j forces the length-a=L+j+3 row pattern 0 1^(L+1+j) 0 at start i, row r. Its F2 span is
 V(i,r,a)=X^i(1+X)^r P_<a,
of rank a. For any two distinct compatible events Shannon proves dim(V∩V')≤4 (same row ≤1). We use that exact lemma, but the following argument controls all larger dependencies.

## 1. Three projections and rank bound for k events

Fix k and a finite mark cutoff J. Let A=L+J+3. Events have integer positions (i_h,r_h) in a triangle of diameter N, h=1,...,k; p_h=2^(-a_h). Set t_h=i_h+r_h. Any nonzero polynomial in the h-th event span has valuation at X=0 in [i_h,i_h+a_h−1], valuation at X=1 in [r_h,r_h+a_h−1], and ordinary degree in [t_h,t_h+a_h−1]. For the last property even after polynomial addition the factor degree is t_h and the remaining polynomial has degree 0,...,a_h−1.

We cluster each of the three coordinate lists i,r,t by sorted consecutive gaps. Choose C>4k+4. There are at most 3(k−1) positive consecutive gaps across the lists. Among disjoint intervals (C^s A,C^(s+1)A], s=0,...,3(k−1), at least one contains none. Choose such s and write H=C^s A. Form clusters by joining consecutive values of gap <=H. Each cluster thus has diameter <=(k−1)H, and different clusters are separated by gaps >CH. H is O_k(A), even though the constant may grow with k. Call the three partitions Π_i,Π_r,Π_t, and put c_d=k−|Π_d|, c=min(c_i,c_r,c_t).

Picking one event from each cluster in a particular projection, their spans are linearly independent because the possible valuation/degree intervals are disjoint. Indeed in a nonzero sum, the unique least valuation (or greatest degree) cannot cancel. Consequently the joint rank of all k event spans is at least (k−c)L. Compatibility then gives joint event probability <=2^{-(k−c)L}; incompatibility gives zero.

## 2. Counting clustered locations

For a fixed triple of partitions, let R be the rank over Q of the formal difference equations on the 2k position variables:
 i_u=i_v within each Π_i class, 
 r_u=r_v within each Π_r class, and
 i_u+r_u=i_v+r_v within each Π_t class.
Use any spanning set of differences for each class. Actual clustered tuples satisfy the corresponding equations to error O_k(H). Therefore their number is at most O_k(N^(2k−R) A^R). To justify without a generic-position assumption, choose R independent integer rows and R pivot columns giving a nonsingular minor. Once all other 2k−R variables are fixed, each of the R independent equations has O_k(A) possible integer right sides; solving the invertible minor gives at most one remaining tuple for each right-side vector. Sum over finitely many possible partitions and scales.

Since i and r constraints use disjoint coordinates, R>=c_i+c_r>=2c. If R>2c, the sum of joint event probabilities is O_k(A^R N^(2c−R))=o(1), using 2^(-L)=O(N^-2). This covers generic higher-order dependencies even when pairwise spans have zero intersection.

The ONLY other possibility with c>0 is R=2c, and then all three cluster partitions are IDENTICAL. Proof: necessarily c_i=c_r=c and all t-equations are redundant in their span. A difference t_u−t_v is implied by i/r class equalities precisely if u,v belong to both the same i class and the same r class. Thus Π_t refines the common refinement of Π_i,Π_r. Hence c_t<=c_common<=c_i=c_r=c; since c_t>=c, equality holds throughout, and the three partitions coincide.

## 3. Local compatibility removes the exceptional rank loss

In the exceptional coincident-partition case, fix a common cluster U. Let I=min i_h and R0=min r_h in it. Each element of the sum of its spans is divisible by X^I(1+X)^R0; after factoring this polynomial its degree is at most
 (max i−min i)+(max r−min r)+A−1 <= (2k−1)H.
So the valuation at X=0 of any nonzero vector of this entire cluster sum lies in [I,I+(2k−1)H]. These intervals are disjoint for distinct common clusters because the separating gap exceeds CH. Therefore the cluster sums form a direct sum (unique minimum valuation). This is why a single arbitrary closeness threshold was not sufficient; the empty-gap scale choice guarantees disjointness even after cancellation within a cluster.

At least one common cluster has >=2 distinct events if c>0. If the tuple is compatible, Shannon's pair-intersection bound gives dimension at least 2L−4 for this cluster; every other cluster contributes at least L. Thus total rank is at least (k−c+1)L−4. Its joint probability sum is now
 O_k(N^(2k−2c) A^(2c) 2^{-(k−c+1)L+4})=O_k(A^(2c)/N²)=o(1).
If incompatible the probability is zero. This closes the entire equality case without assuming any higher-order general-position law.

If R=2c=0, all clusters are singleton and rank is exactly sum_h a_h, so joint probabilities factor exactly. If c=0 but R>0 it was already covered. Distinct event tuples with any non-singleton cluster have at least one difference in i,r,t bounded by O_k(A), so their contribution to the unrestricted PRODUCT probability sum is O_k(A/N)=o(1). This uses only O(N^(2k−1)A) locations and p_h=O(N^-2). Repeated events excluded by factorial moment counting contribute even less; distinct marks at one placement are incompatible.

## 4. Exact joint convergence and compound law

For any finite collection of marks, any fixed joint factorial moment of their counts sums the above probabilities over distinct event placements. Every bad clustered class is negligible, while the rest factor exactly. Since one-mark expectations tend to λ 2^(−j−3), ALL joint factorial moments converge to products of these means. The Poisson law is moment determinate, so the finite vector of mark counts converges to independent Poisson variables of these respective intensities. This is joint convergence of actual unaligned guarded seed counts, not just first and second moments.

The geometric expectation tail bound is uniform:
 E sum_{j>J} w_j Y_j <= C λ_N sum_{j>J}(j+1)(j+2)2^(-j),
which tends to zero uniformly as J→∞; the boundary/input correction R_L tends to zero in probability by Shannon's exact decomposition and moment estimate. Thus Z_L converges to a compound Poisson variable with intensity λ/4 and independent geometric triangular marks W=(J+1)(J+2)/2, P(J=j)=2^(-j−1). Its PGF is

 exp[(λ/4)(sum_{j>=0} 2^(-j−1) z^((j+1)(j+2)/2)−1)].

In particular the exact threshold survival probability is
 P(Z_L=0) → exp(−λ/4), 
 P(Z_L>0) → 1−exp(−λ/4).
Since existence of a zero L-window is exactly the event that the longest all-zero row run is at least L, this also establishes its lattice extreme-value law along every subsequence with N²2^(-L)/2→λ. The mean λ and variance13λ from Shannon are recovered exactly. This resolves the stated higher-order fair-bit target; it says nothing by itself about actual prime adjacency or the Gilbreath conjecture.

## Archive crosswalk

* [Ambient/admissible Pascal clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ambient-clock-versus-admissible-pascal-clock.md): the three projections of a span (valuation at zero, at one, and leading degree) are individually incomplete; the equality case in their joint rank budget is precisely a common physical local cluster.
* [General hidden arity and marked subgroup overlap](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction): even when all pairs of spans are independent, the position-equation rank charges higher joint dependencies. The only saturated equality forces the same class across all three projections.
* [Guarded CRT affine peeling](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-peeling-parity-tree-depth.md): the empty-gap scale is a local peeling step that makes the full span sum disjoint, while actual boundary guards enforce the compatible-pair rank. This merges the admissible rank and physical-clump perspectives instead of estimating descendants as independent windows.

The proof is entirely linear algebra and finite-dimensional factorial moments. No use of an unverified prime stochastic model.
