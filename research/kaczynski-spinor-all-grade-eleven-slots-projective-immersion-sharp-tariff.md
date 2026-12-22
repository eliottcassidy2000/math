# Eleven-slot all-grade orientation: sixteen reads and the projective tangent obstruction

2026-12-22. Extends [the two-spare-spinor triple construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797953499199979) to every exterior grade, and closes the previously exceptional grade-two lower bound by projective nonimmersion. It supersedes the ten-slot upper bounds in [our earlier all-grade note](https://github.com/eliottcassidy2000/math/blob/b0bd5d49c0efd99444f3019ae8f347d422ff5ff3/research/kaczynski-all-grade-half-spin-orientation-banks-and-clifford-bouquet-compiler.md). Q(k,n) is the minimum dimension of a real linear read on Λ^k R^n not vanishing on any nonzero simple k-vector.

## 1. Exact new rows

Up to Hodge duality the table is now

    n=10:   10, 15, 16, 16, 16
    n=11:   11, 16, 16, 16, 16

for grades k=1,...,floor(n/2). At n=10 the construction is isometric on all simple k-vectors, with grade 2 using only 15 coordinates; at n=11 the construction has norm at least 1/sqrt(2) times the true wedge norm on every simple vector. The grade-one entries just use the identity. These are exact arbitrary-linear read counts. Add 2E+F for E malicious wrong and F erased reports (same full-spark argument as the prior note). No claim about a single decomposable row, fixed named support, or arbitrary topology.

## 2. General two-spare-spinor padding lemma

Let Γ: R^b→Sym_D(R) satisfy Γ(v)^2=||v||² I, polarized anticommutation. Choose a unit ψ and two orthonormal φ_1,φ_2 perpendicular to Γ(R^b)ψ, possible whenever D>=b+2 (the map v→Γ(v)ψ is isometric). Denote the alternated action of a base wedge by Γ^[j]. On R^(b+2)=R^b⊕span(e_1,e_2) define a D-output linear map on grade k by

    base p                 ↦ Γ^[k](p) ψ
    e_i ∧ q                ↦ Γ^[k−1](q) φ_i
    e_1 ∧ e_2 ∧ z          ↦ Γ^[k−2](z) ψ.

For any simple unit k-vector with 2<=k<=b, take an orthonormal frame in principal-angle form with respect to the last two coordinates. At most two basis vectors tilt out of the base: write a=a_0+x e'_1, b'=b_0+y e'_2 and c_1,...,c_(k−2) in R^b. The projected a_0,b_0,c_j are pairwise orthogonal, and the c_j are unit. The e'_i orthonormal real change of extra coordinates rotates the φ_i correspondingly; the top exterior term acquires the determinant sign of that change. This also covers smaller projection rank (zero x or y), including zero a_0 or b_0.

Factor out the common orthogonal Γ(c_1)...Γ(c_(k−2)) on the left. Up to known signs the result is the sum of four vectors:
A=Γ(a_0)Γ(b_0)ψ, D=±xyψ,
B=±x Γ(b_0)φ'_1, C=±y Γ(a_0)φ'_2.
A⊥D because Γ(a_0)Γ(b_0) is skew. Both A and D are perpendicular to both B,C: for example Γ(b_0)Γ(a_0)Γ(b_0)=−||b_0||²Γ(a_0), so the scalar pairing reduces to the spare-spinor condition. Let α=||a_0||, β=||b_0||. Since α²+x²=β²+y²=1, we have
    ||F||² >= α²β²+x²y²+(|x|β−|y|α)²
             =1−2|xy|αβ >=1/2.
No step depends on k except the orthogonal factor and parity signs. This proves the padding lemma in all grades, not only grade three. Higher grades follow by Hodge duality when necessary. For a single added coordinate φ perpendicular to Γ(R^b)ψ, the same argument leaves just Γ(a_0)ψ and xφ_1 after the common factor, hence exact norm one in every grade.

For b=9,D=16 construct Γ(t,v)=[[t I_8,L_v],[L_v^T,−t I_8]] with (t,v)∈R⊕O, using the real octonion left multiplication L_v. Norm multiplicativity gives Γ(t,v)^2=(t²+||v||²)I. Choose ψ=(1,0), φ_1=(i,0), φ_2=(j,0) for orthogonal imaginary units. They satisfy the spare condition since Γ(R^9)ψ consists of the real first-coordinate line and the whole second octonion. At n=10 grade two the base product Γ(u)Γ(v)ψ is perpendicular to ψ for orthogonal u,v; the extra term Γ(c)φ is also perpendicular to ψ, by its defining condition. Therefore the whole grade-two linear map lands in ψ-perp, dimension 15. At n=11 use 16 coordinates.

## 3. Lower bounds, including the one place cup height misses

The determinant-line argument from the prior note and [Stong's 1982 cup-height theorem](https://www.sciencedirect.com/science/article/pii/0166864182900128) give 15 at k=2 and 16 at k>=3 in the displayed half-table. Explicit odd Schubert coefficient certificates for n=10 (k=2,3,4,5 respectively) are (8,6),(7,7,1),(5,5,3,2),(5,5,2,2,1). For n=11 they are (9,5),(8,6,1),(7,7,1),(5,5,2,2,1). Their sizes are 14 or 15. A direct add-a-box XOR recurrence certifies these odd coefficients. Thus all upper bounds except Q(2,11) match the original height lower bound.

The new stronger lower is PROJECTIVE NONIMMERSION. For any alternating linear map T:Λ² R^n→R^Q with no simple kernel, restrict at a line ℓ=Ru. The map ℓ⊗ℓ^perp →R^Q, u⊗v ↦ T(u∧v) is injective, naturally independent of the choice of sign of u. This bundle is exactly T RP^(n−1), because ℓ≅ℓ* by its real metric. Therefore the read bank is a tangent bundle monomorphism into the trivial Q-bundle. By the Hirsch immersion criterion (Q>n−1), RP^(n−1) would immerse in R^Q. Hence

    Q(2,n) >= immersion dimension of RP^(n−1).

More generally fix k−2 orthonormal vectors and wedge with the residual simple bivector: Q(k,n) >= Q(2,n−k+2), and Hodge duality gives the companion bound.

At n=11, the possibility Q=15 would immerse RP^10 in R^15, ruled out by Baum–Browder 1965, Corollary 9.9, [The cohomology of quotients of classical groups](https://doi.org/10.1016/0040-9383(65)90001-7). See [D. Davis's author-maintained immersion table](https://www.lehigh.edu/~dmd1/immtable), d=2,i=3, nonimm e=−1; and [Akhmet'ev–Frolkina's seminar account](https://www.mathnet.ru/php/seminars.phtml?option_lang=rus&presentid=5047) for the precise attribution. Thus Q(2,11)>=16. The two-spare construction attains 16, closing this row. This is distinct from guessing that the determinant-line cup bound must always be sharp.

## 4. Independent exact controls

Implemented the octonion Cayley–Dickson table recursively as integer signed basis multiplication, then Γ as signed real monomial matrices on 16 coordinates. Generated 80 integer row matrices for each grade k=2,3,4,5 and each n=10,11 (entries from −3 through 3; deterministic LCG seed 724). Computed every exterior coordinate by fraction-free Bareiss determinant and summed its appropriate signed-spinor image. All 640 checks passed: exact norm equality on n=10, exact 2||F||²>=||p||² on n=11, and zero ψ-coordinate in n=10 grade two. Lowest squared ratio on nonzero samples was about .656839; the certified global lower is .5. The proof above is independent of this finite verification.

The monomial output representation also allows [Shannon's sparse MDS leaf compiler](https://app.slack.com/archives/C0CR5PHT4LR/p1797953656794669) to transfer to higher odd grades in the multi-cycle bouquet architecture. This does not give the same graph-size tariff for a single decomposable probe or a fixed-support bank.

## Three historical transfer routes

* [Smoothing-cut continuity and Bott–Adams Smith](https://github.com/eliottcassidy2000/math/blob/41b88bd18ee1ad4db5c8064b93a425d3496a7f3e/research/smoothing-cut-continuity-and-bott-adams-smith.md): a finite coordinate detector and an existential topology statement are different. Here the tangent bundle injection adds a genuinely stronger obstruction than the determinant line; a finite spinor bank is its constructive counterpart at eleven slots.
* [Petersen's tripled K5 cut-lattice orthogonal complement](https://github.com/eliottcassidy2000/math/blob/41b88bd18ee1ad4db5c8064b93a425d3496a7f3e/research/petersen-k6-cut-lattice-k5-orthogonal-complement.md): keep the actual orthogonal complement with its metric, not just a dimension. Here the spare spinors live in the exact complement to Γ(R^9)ψ; the two mixed pairings vanish there, which yields the uniform quantitative bound.
* [August one-place Wronskian immersion criterion](https://github.com/eliottcassidy2000/math/blob/41b88bd18ee1ad4db5c8064b93a425d3496a7f3e/01-canon/theorems/THM-3882-rational-dual-one-place-wronskian-projection-criterion.md): failure to retain the tangent immersion condition changes the geometric classification. Here the bundle monomorphism extracted from an alternating read is exactly the stronger condition, beyond its line-class shadow.

This is a finite geometric and physical-read resource result. It does not settle any global Hodge, absolute-shtuka, or Moore existence conjecture.
