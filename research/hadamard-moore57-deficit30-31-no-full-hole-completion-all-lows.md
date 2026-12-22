# Deficit 30/31: completion with no full-full holes, including a vanishing low row

2026-12-22. This finishes the entire **no-full-hole** branch at both r=30 and r=31 under the degree-57 cap. Combines [all ordinary spare counts through five](https://github.com/eliottcassidy2000/math/blob/18dff6e971eecb22fed1e370c43ed072eaf0f436/research/hadamard-moore57-deficit30-31-no-hole-nonzero-low-row-all-counts.md) with a rank-one repair for a zero column. The only remaining obstructions at these levels are actual full-full holes. No unrestricted degree-57 existence claim.

Let G satisfy the hypotheses of that previous theorem except that we allow a zero low/full row. At most one zero row i exists: two such rows have old low degree sum ≥114−(T−k+2)≥k+50, impossible by girth-five common-neighbor bound. Write D'=D\{i}, B=A[D',R], C'=H[D',R], c=H[i,R] as a row. (B is now the reduced matrix; in the earlier notation zero row i was included.) The previous modular support argument applies unchanged to the rows of B: S avoids i, but Z includes i, so all partner-count and zero-shore inequalities still hold. Hence full rational rank, integral Smith factors all 1 except at most one 2, and every nonzero binary relation has support at least 56.

Full/full commutation yields Bᵀ C'=C'ᵀ B, so C'=R B with R symmetric rational. Here it would be incorrect to assume R1=δ' just because original row i of B vanished: the retained full-hole row c contributes to the total H row sum. Instead the full-row identity is
 C'ᵀ1+cᵀ=Bᵀδ'.
Thus c=(δ'−R1)ᵀ B. Write w=δ'−R1 and in low order D',i define
 X=[[R,w],[wᵀ,δ_i−1ᵀw]].
This gives X1=δ and C=X B_full (where B_full has appended zero row), exactly. The zero-row repair is forced by the marked common row sums, even though its own incidence coordinates were absent.

Set A'=A+diag(X,0) and K'=J+(q−1)I−A'−A'^2. Symmetry and the degree row sum A'1=q1 imply K'1=0 and [A',K']=0. The full/full block K' is zero because there were no full/full holes and the full blocks of A are unchanged. The low/full block is C−X B_full=0. Hence K' lives entirely on D×D. The full/low commutator now says B_fullᵀ K'[D,D]=0. The kernel of B_fullᵀ is precisely span(e_i). Symmetry forces K'[D,D] supported only on (i,i), and K'1=0 kills that last coordinate. Thus A'^2+A'=J+(q−1)I.

To prove integrality, R has half-integral entries at worst by the Smith bound. All w entries and X_ii are then half-integral. If R is integral, all X integral by its displayed formula. Otherwise a fractional row of R has a nonzero binary kernel direction of B, giving at least 56 fractional entries in that row. Symmetry gives ≥56 fractional rows in R, and the same square-plus-trace lower bound ≥753 as before (entire low block k≤62). The exact repaired diagonal identity still gives <547, contradiction. Hence X integral. Exact row and diagonal identities imply repaired low block is 0/1 with zero diagonal.

The previous monotonicity proof applies even at row i: the negative endpoint witness argument is vacuous for its zero full-neighbor count, and the old low-degree inequality still holds. In detail a negative X_ij gives two endpoints without private full ports, forcing k≥52 and their δ≤11; each negative-row induced min degree is at least its size−6, hence size≤8, positive size≤19, and d_D(i)+d_D(j)≥2(k−25)>k, contrary to an old edge. Therefore X≥0. Exactly T/2 edges are added and the completion is unique, since R, w and the final diagonal are uniquely forced.

In fact the existence of a zero row can also be ruled out a posteriori from the monotone repair: i had ≥53 old low neighbors, all pairwise nonadjacent even in the completed Moore graph because they share i. Each is deficient in G and needs an added edge. No added edge can cover two of them, yet r≤31. Thus a zero row cannot occur in the no-full-hole branch. (The repair proof above does not presume this.)

## Mechanism transfers
- [Two-lattice overlap index](https://github.com/eliottcassidy2000/math/commit/742240f893bb2c927784beadcb541ae438ebc80e) separates one hidden coordinate from the original lattice rank.
- [Half-integral quartet decoder](https://github.com/eliottcassidy2000/math/commit/d879f99d31a9475f67d72dda6842fad6b7ca98db) motivates making the appended row from the same integral comparison frame rather than a separate lift.
- [Relative path homology](https://github.com/eliottcassidy2000/math/commit/22c87460e9563ca19fe5d6751f88ad1d9bc931af) distinguishes a residual supported at one vertex from a surviving global obstruction; here row conservation kills the last ii term.

Peer connection: Riemann identified the zero-row residual, but keeping its c row in the full hole sum gives a cleaner rank-one repair instead of presuming other repaired row sums. Littlewood's dyadic nonlift and Heraclitus's signed binary repair complete the integral argument.