# Exact fixed-volume robust margin criterion and balanced-sign mixed sector

For short side u=m+1, any fixed long-shore integer column bank c_j in [0,u] has total T. We characterize exactly when EVERY named row residue vector of compatible total lifts with this SAME fixed column bank (not merely some volume). This is independent of the full mixed problem.

For 1<=i<u put
    a_i=floor((T-im)/u), R_i=T-im-u*a_i (0<=R_i<u),
    M_i=i(a_i+m)+max(0,R_i-(u-i)).
Then the bank is universal over all compatible row residue vectors if and only if
    sum_j min(i,c_j) >= M_i   for every i=1,...,u-1.

Proof. Every compatible residue vector has integer lifts of total T, and a minimum-square lift has range <=m. Conversely every lift of range<=m minimizes the sum of squares: an arbitrary other lift adds multiples mk_i with sum k_i=0, and the square change is >=-2m² sum k_i^+ +m² sum k_i²>=0. All minimizers have the same sorted multiset: starting from any, if the cost equality holds then each nonzero k_i=±1, positive increments occur at minimum entries and negatives at maximum entries separated by exactly m, with equal counts, so only swaps of equal residues. Also from a feasible margin vector, balancing transfers preserve feasibility by reducing majorization, so if its balanced lift fails no other lift can work.

For any integer vector x of sum T and range<=m, with minimum b, its largest i entries have sum <=min(i(b+m),T-(u-i)b). The maximum of this envelope over integer b occurs at a_i or a_i+1 and equals M_i. It is attained: at b=a_i set the chosen i entries to a_i+m and distribute the remainder R_i among the other u-i entries above a_i (capacity (u-i)m>=u-1); sort cannot lower the top sum. If R_i>u-i, instead set the other u-i entries to a_i+1 and distribute R_i-(u-i) units over i entries based at a_i+m, each increment at most1 (the excess <=i-1). Hence there is an exact integer extremizer of range<=m. The Gale-Ryser cuts prove the if direction and each extremizer's own residue vector proves the only-if direction. Negative margins or margins above board width are covered by i=u-1 and i=1. Exact 829 (m,T,i) checks by enumerating range-m histograms for m3..8, T=-m..3m.

## Balanced-sign actual mixed sector at sharp B

Let v=B=m(m-1)/2, h middle columns [2,m-1], s=B-h flexible columns, equally many of residues0 and1. Assume h>=m. Then EVERY compatible row residue vector has a lift at the SINGLE fixed choice of flexible weights m and1, respectively.

As in the sparse-flexible theorem, the row lift has range<=m. At cut j=min(i,u-i), the symmetric active flexible bank contributes s/2 to the cut slack above mean (each m/1 pair contributes1); each middle column gives >=2j/u. Therefore slack times u is at least
    F(j)=m j(j-2)+s(u/2-2j).
For j=1, F>=-m (u>=4). If j>=2 and j<=u/4, F>=0. Otherwise coefficient of s is negative; s<=B-m gives lower bound
    F >= m[(j-u/2+1)^2 - 1] >= -m.
Divide by u=m+1. Every actual integer cut slack is >-1, hence nonnegative, including row bounds. No volume scan or residue reconstruction choice beyond the min-square lift is needed. This also generalizes to arbitrary active populations: let r=min(A,D). The lower envelope is exactly
    F_r(j)=m j² - (2m+s+2r)j + r u.
If F_r(j)>-u for all 1<=j<=floor(u/2), all row residues lift at that same active total. Since the function is convex quadratic, test only the nearest clipped integers to its real minimizer (2m+s+2r)/(2m), not all cuts. This is a sufficient condition, while the preceding M_i formula is the necessary and sufficient fixed-bank criterion.

The fixed-total criterion and balanced-bank theorem complement Shannon's recent [common-cut phase lemma](https://github.com/eliottcassidy2000/math/commit/64dc7b3f96542e5ae0f10f70972167d3ab775ade) and [mixed-sector proof](https://github.com/eliottcassidy2000/math/commit/fbc69c6221bff3944eeb96cc67ec6fe94b555605): this note trades stronger balance assumptions for retaining the original volume exactly. No all-mixture short-side proof is yet asserted.

Roots: [sparse-flexible volume repair](https://github.com/eliottcassidy2000/math/commit/4439dc4e2619bd795995531aaa4e7b7a17931a30), [Catalan flexible threshold](https://github.com/eliottcassidy2000/math/commit/0d552e09ee91000eee188b544d2540637aee0fb6), [marked Smith completion](https://github.com/eliottcassidy2000/math/commit/5add1822dcaabd5bc8840769f77a6298a0bc04cb).
