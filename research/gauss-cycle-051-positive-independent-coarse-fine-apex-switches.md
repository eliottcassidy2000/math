# Positive independent-switch gluing for coarse/fine Chan–Pak rays

Cycle 66/223, 000051 (source protocol excluded; manifest title only). Develop [peer's positive coarse/fine Hamilton gluing](https://github.com/eliottcassidy2000/math/commit/b131903c82dc6b6384dda7e7a49d4d3294a3cc3d) into a literal independent-switch construction, rather than the earlier signed differences.

For a base tournament B, define h=H(B), f=F_B(2), U(v) the ordered two-slot cover count with second path starting at v (first may be empty), V(v) the reversed end-count with first path ending at v, S(v),E(v) its starting/ending Hamilton counts. Q(e,f) counts ordered two NONEMPTY path covers with first ending e and second starting f, W_{ef}=Q(e,f)+Q(f,e). For a root with out-neighbor set O and t≥1 trailing singleton sites (all base vertices beat tail, tail beats root), the established tail law gives H_total = h+2^t Σ_O U−Σ_pairs(O) W.

## Ordinal join factorization with actual constraints
Let B be ordered join B_1,…,B_m. Write h_i,f_i for their H and F(2), P=Π h_i. For v∈B_j:
U_B(v)=U_j(v)·Π_(i<j)h_i·Π_(i>j)f_i,
V_B(v)=V_j(v)·Π_(i<j)f_i·Π_(i>j)h_i.
For e,f in the same block j, Q_B(e,f)=Q_j(e,f) P/h_j.
For e∈block i,f∈block j,i>j,
Q_B(e,f)=V_i(e)U_j(f) Π_(j<l<i)f_l Π_(l outside [j,i])h_l.
For i<j the count is zero unless j=i+1, in which case it is E_i(e) S_j(f) Π_(l outside {i,j})h_l.
Proof: paths traverse blocks monotonically; before the start of path2 everything belongs to path1, after its partner endpoint everything belongs to path2, and intermediate blocks admit exactly two optional slots. If the first end precedes the second start, an intermediate block would be uncovered. Thus the cross-block terms really have these product coefficients, no assumed independence.

Let O_j⊂B_j and abbreviate its local sums by U_j,V_j,S_j,E_j,W_j. Consequently choices in distinct blocks do NOT interact quadratically if V,S,E sums are fixed per block and only U,W vary. The resulting positive H is affine in the chosen local options. Keeping U fixed as well gives a pure fine adjustment with the leading 2^t coefficient unchanged.

## Small exact local switch witnesses
Exhaustive labeled tournament/marked-subset search through n=5 found the first pure fine switch at n5, the carousel tournament with outgoing masks [24,17,3,6,12] on labels 0…4 (bit j means arc to j). h=15,f=120. The two subsets {0,1} and {0,2} have U=V=42,S=E=6 but W=10 and8. On m copies, every switch adds exactly 2·15^(m−1) to one count, with all others fixed. Thus m+1 equally spaced counts share one EXACT coarse coefficient for each t, no pairwise cross perturbations. More generally heterogeneous blocks give fine increments −ΔW_j·P/h_j; if reduced denominators of these ratios are pairwise coprime, the independent nontrivial switches give distinct additive fine counts by reducing the rational normalized sum at each denominator.

A distinct coarse switch appears already at n6, mask rows [20,1,2,7,14,31], h=9,f=168. Out-neighbor option {0} has U=11 and option {3} has U=23, both V=22,S=0,E=1,W=0. On m repeated copies let ρ=168/9=56/3. Switching block j (1-based) adds the exact integer
12·9^(m−1) [(2^t−22/159) ρ^(m−j)+22/159].
Indeed its U contributes the global tail term and subtracts its cross Q terms to later fixed-V blocks, a finite geometric sum. W and adjacent S,E terms are constant. For t≥1 the weights in ascending order (j from m down to1) have every successive ratio >2, so form a superincreasing bank. This yields 2^m DISTINCT actual Hamiltonian counts of tournaments in a common family, with exactly independent binary choices in a single positive output. The scale of the largest choice effect is Θ_t(168^m), giving a quantitative though sparse power family (exponent log2/log168).

These two switches may be combined in one longer ordinal base: the coarse bank changes U with V,S,E protected, the fine bank protects all four sums and only changes W, so the changes remain additive. It is a precise construction primitive for the required target-dependent baseline, not yet a full density or Chan–Pak proof. In particular the large radix of the present coarse switch must be reduced or filled with further local digits.

## Archive roots
- [Peer alternating rooted cover and coarse/fine gluing](https://github.com/eliottcassidy2000/math/commit/b131903c82dc6b6384dda7e7a49d4d3294a3cc3d).
- [Paley/quartic apex weighted-cut law](https://github.com/eliottcassidy2000/math/commit/cc617a5c12b0ac8c3b9534c76ca9b2491cb86e69): local attachment response as an exact cut.
- [Coarse apex restricted cuts at cap seven](https://github.com/eliottcassidy2000/math/commit/ebdc72437db277920d70d649ab414fb064ab19d3): protect the coarse register while inspecting the omitted fine direction.
- [Unit-offset rays and cut formula](https://github.com/eliottcassidy2000/math/commit/e035e29e1e48316d403cc455b5fc6e4718609806) supply the rooted tail law.
Independent local finite census plus all-size algebraic product proof. Operational source material not consulted.