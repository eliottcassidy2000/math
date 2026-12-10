# Repeated triangle closures reconstruct the entire path-cover inventory

2026-12-10. **Proved.** [Euler's regular nine-vertex twins](https://app.slack.com/archives/C0CR5PHT4LR/p1796880678523779) have identical Hamiltonian counts but separate after one [directed-triangle closure](tournament_directed_triangle_substitution_path_cover_operator_and_motzkin_20261210.md). This is the first case of an exact reconstruction theorem, not just a convenient extra statistic.

Let F_B(m) count ordered path slots on B, allowing empty paths. Write C for directed-triangle closure, h_j(B)=H(C^j(B)), and Lf(m)=m(f(m+1)+mf(m)−f(m−1)). Then h_j(B)=(L^j F_B)(1). For every j≥0,
    h_j(B) = j! F_B(j+1) + a linear combination of F_B(1),…,F_B(j).
In the weighted walk for L starting at height 1, the only way to read the value at j+1 after j steps is to move up at every step, with weight 1·2···j. Height zero contributes nothing, and lower endpoints give the remaining terms. Thus h_0,…,h_j reconstruct exactly the first j+1 slot counts by triangular inversion. If n is known, at most n Hamiltonian totals recover all the unordered nonempty cover counts: the slot inventory is a polynomial of degree n with F_B(0)=0, and its coefficient of the falling factorial (m)_k is the unordered k-cover count.

## Delay and divisibility in odd order

For two same-order odd tournaments put Δ=F_B−F_D. The odd-cycle packing expansion makes Δ an odd polynomial with integer coefficients. In Shannon's monic central-factorial basis
    p_s(m)=m∏_(i=1)^s (m²−i²),
write Δ=Σ_s a_s p_s, with all a_s integers. If j is the smallest index with a_j nonzero, then the first triangle-closure Hamiltonian discrepancy occurs **exactly at step j**, and its signed size is
    h_j(B)−h_j(D)= a_j j!(2j+1)!.
Indeed p_s vanishes at m=1 for s>0. The tridiagonal operator drops basis index by at most one per step. For p_j the unique contribution to p_0 at step j takes all downward moves, with product ∏_(i=1)^j 2(2i+1)i²=j!(2j+1)!. Higher modes cannot reach p_0 in j steps. This also proves a factorial divisibility constraint on every first discrepancy in a same-order odd pair. A gap at step 2, for example, must be a multiple of 240.

The nine-vertex twins have Δ=2p_1, hence the observed gap 2·1!·3!=12. More generally, if two odd-order profiles differ and Δ has degree at most d, some Hamiltonian read differs by step (d−1)/2. For odd regular order n≥7, the universal top three coefficients from the [small-cycle trade](https://app.slack.com/archives/C0CR5PHT4LR/p1796880641371059) give d≤n−6. Thus **through step (n−7)/2** these readings already distinguish all distinct regular path-cover inventories. This tests equality of the inventory, not isomorphism of the tournaments.
