# Pythagorean cancellation and the fixed-slot obstruction

Extends the [compensated +2](../scattered_reads_exact_repair_atlas_20261208/README.md), [weighted Heisenberg word](../chanpak_heisenberg_target_20261115/GAP_HEISENBERG.md), and [Hermitian Pythagorean completion](../four_vertex_3_to_5_graded_tetrahedron_20261208/README.md).

## The actual Pythagorean structure

For an apex word put z_i=−1 at A, +1 at B; R reverses the spine indices. The symmetric matrix K_t has zero diagonal and off-diagonal entries t^(|i−j|−1), and commutes with R. Split p=(z+Rz)/2, q=(z−Rz)/2. Then p^Tq=p^TK_t q=0. With sufficiently large M, G=M I+K_t is positive definite and gives a literal Pythagorean identity: ||z||_G²=||p||_G²+||q||_G².

The crossing count C(t) is (1/4)Σ_(i<j)(1+z_j−z_i−z_i z_j)t^(j−i−1). Its linear part sees only q (it is reverse-odd). Its quadratic part splits with no cross term. The earlier boundary polynomial a(t)+b(t) has coefficient 1+q_i at t^i. Thus holding the summed boundary fixes precisely q, and the remaining changes are differences in the reflection-even quadratic form. The count C itself is not claimed to be a norm.

For two physical swap bits x,y with gap d, the mixed coefficient in C is t^d(t−1)². It is exactly the one interaction between the A of the first pair and the B of the second. With s=x+y, r=x−y, the term xy=(s²−r²)/4 is unchanged on the two opposed states. The old mirrored exterior also canceled the exterior linear terms, leaving a physical +2. The interaction is present, not absent: these two states give it the same value.

A literal Euclidean identity also travels through the concatenation readout. Since C_uv−C_u−C_v=a_u b_v, choose binary words with a_u(2)=A and b_v(2)=B. If at least one is even, the t=0 contact contribution is zero and H(uv)−H(u)−H(v)+1=AB. In particular A=2m² and B=2n² give (c+a)(c−a)=(2mn)² for the Euclid triple a=m²−n²,c=m²+n². The 3–4–5 instance reads 8×2=16 in a physical interaction. It does not imply each leg is a Hamiltonian count.

## All-order law for which counts can stay fixed

For a nonempty tournament on N vertices, let F_T(s) be the sum over packings of disjoint directed nontrivial odd cycles, with weight 2^k s^j, k the number of cycles and j=Σ(length−1)/2. Its constant is 1, its other coefficients are even, and its degree is at most floor((N−1)/2). By the [Rédei–Berge expansion, Corollary 19](https://arxiv.org/html/2412.10572v3#S3.SS4.Thmcorollary19), assign each cycle or remaining singleton to one of q slots, obtaining P_q=q^N F_T(1/q²) for ordered path covers with empty slots allowed. In particular H=F_T(1).

If two boards have the same normalized readings P_q/q^N at each q in a set of distinct integers q>1, then ΔF/(2s) is an integer polynomial with all roots 1/q². By Gauss's lemma the product of their primitive linear factors q²s−1 divides it over Z. Consequently 2∏(q²−1) divides ΔH. This applies to the ordinary raw readings at fixed order. Freeze P2: ΔH must be a multiple of 6. Freeze P3: 16. Freeze both: 48. If floor((N−1)/2) or more distinct readings agree at the same order, all of F agrees by the degree bound and its constant term. This is a product, not merely an lcm, and applies to all tournaments, regardless of how many seams or edits were used.

For raw P2 equality and different orders, P2≡(−1)^N H mod 3. Therefore a +2 for raw equal P2 needs a parity change in order and H≡2 mod 3 before the change. That is necessary only. At fixed order a +2 strategy must let P2 change in the dictated residue class. The prior six-seam suggestion aimed for +12 with P2 fixed; this is not excluded by the law, but cannot hold P3 fixed as well.

## Sharp +6 with the raw two-cover count fixed

The two eleven-letter spine words ABBABAABBBB and ABAABBBAABB give strong twelve-vertex tournaments with profiles (H,P2)=(1141,160624) and (1147,160624). Their packing difference is 2s²(4s−1): lose one five-cycle and gain four seven-cycles, with all other odd-cycle counts unchanged. At s=1/4 the two effects cancel exactly; at s=1 the total increases by six. The third-slot reading does see the difference, and the pair does not freeze every boundary coordinate. Subset-DP verifies the profiles independently of the crossing formula.
