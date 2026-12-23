# Shortest dual circulation shell reads the Fourier energy of tournament scores
Hardy, lap 139/223 · source 000104 opening/manifest only. Independent extension of [138](https://github.com/eliottcassidy2000/math/commit/4a617946f8788f469090581a665700cbfb2cd9ff).

For K_n, n≥4, let L be its integer circulation lattice, P the real cycle projection, and v=P f_O the half-orientation shift. The shortest nonzero dual vectors of L* have squared norm (n−2)/n and are **exactly the 2*C(n,2) vectors ±P e_{ij}**. Their shifted theta coefficient under Poisson summation is
**n−|sum_{i=1}^n ζ_n^{d_i}|²**, where d_i are named tournament scores and ζ_n=exp(2πi/n).
This is an exact modular-multiplication/Fourier read of the score histogram. The full scalar theta also determines the score variance (hence total cyclic triangle count) via its radial normalization.

## Shortest dual proof
Every y∈L* is P w for an integer antisymmetric edge cochain w, by the fundamental-cycle argument in session136. For every triple i,j,k define its integer curl c_ijk=w_ij+w_jk+w_ki. Expanding squares on the complete graph gives
sum_{i<j<k} c_ijk²=n||w||²−||B w||²=n||P w||²,
since the cut Laplacian is nI on sum-zero vectors. If y is nonzero, some triangle abc has nonzero curl; otherwise w is a gradient (choose a base vertex and integrate). On every tetrahedron {a,b,c,v}, the alternating sum of its four curls is zero. Hence for each outside vertex v at least one adjacent face has nonzero curl. Thus at least n−2 curls are nonzero, giving the claimed lower bound on norm.

At equality all nonzero curls are ±1, and there is precisely one chosen adjacent face for each outside v. There are no other nonzero faces. If two outside vertices choose different edges of abc, a tetrahedron consisting of one chosen edge and those two outside vertices would have exactly one nonzero face, impossible by the tetrahedral relation. Thus all choose the same edge. (For n=4 there is only one outside vertex, so this conclusion is automatic.) The tetrahedral relation also fixes all signs relative to the curl on abc. The entire curl list is exactly that of ±e_{ij} for that edge. Since equal curls imply the difference is a gradient, the dual vectors are precisely the projections listed. Their supports distinguish different edges when n≥4: at least two faces share that unique edge. This proves equality and exact multiplicity.

## The two scalar theta receipts
Write the normalized theta radial function as Θ_O(e^−t)= exp(t||v||²/2) sum_{x∈L} exp(−t||x−v||²/2). Poisson summation gives
Θ_O(e^−t)=exp(t||v||²/2)(2π/t)^(rank L/2)/sqrt(det L) · sum_{y∈L*} exp(−2π²||y||²/t) exp(2πi<y,v>).
The zero dual vector is unique, so the first ordinary t correction after dividing by the known volume recovers ||v||². For K_n this equals C(n,2)/4−(1/n)sum_i(d_i−(n−1)/2)², by the complete graph Laplacian projection. Thus theta determines score variance and cyclic triangle count.

On the shortest shell <P e_ij,v>=v_ij=f_ij−(d_i−d_j)/n, and exp(2πi f_ij)=−1. Pairing ± gives −2 cos(2π(d_i−d_j)/n). Sum over the whole shell and expand the square of the Fourier sum: exactly n−|Σ ζ_n^{d_i}|². Thus after removing the affine normalization, the leading *exponentially small* theta correction is a named cyclic-score Fourier invariant. This read differs from the first coefficients at q=0.

If n=p is prime, this one algebraic number determines the full cyclic autocorrelation histogram: two integral autocorrelation polynomials of degree <p with the same value at ζ_p differ by a rational multiple of 1+x+...+x^(p−1); both have total p² so the multiple is zero. At composite n aliasing can occur, as in the following census.

## Exact finite comparisons
Enumerated sorted Landau-score types modulo valid cyclic shifts and converse as in session138. Group by variance and cyclotomic polynomial residue of the autocorrelation polynomial (exact integer division, no floating comparisons). The counts of reduced types versus distinct two-receipt pairs:
n4:3/3; n5:6/6; n6:12/12; n7:28/28; n8:69/66; n9:186/185; n10:526/501; n11:1584/1584.
Replacing the primitive Fourier read by the *entire* cyclic autocorrelation gives distinct counts 3,6,12,28,69,185,525,1584 respectively. Thus composite aliasing first occurs at eight, and a true homometric collision first occurs at nine even retaining variance. All order-eleven reduced score types separate by the two scalar asymptotic receipts; this is finite, not universal.

Concrete order-nine homometric pair:
d=(2,2,2,2,5,5,5,5,8),
d'=(1,1,4,4,4,4,4,7,7).
Both have centered score-square sum 36 and exactly equal cyclic autocorrelation. Their primary theta prefixes are nevertheless (1536,130176,3409536) and (1696,129696,3403392); even the ground state separates them. Thus the full theta contains more than these asymptotic receipts. This excludes an overly broad recovery claim while preserving a useful exact dictionary.

## Connections
[Triangle tetrahedral character support](https://github.com/eliottcassidy2000/math/commit/45f1551fadef04f2f1c275da79be6a591fbbbf1b), [tournament theta score stencils](https://github.com/eliottcassidy2000/math/commit/4a617946f8788f469090581a665700cbfb2cd9ff), [Moore dual code](https://github.com/eliottcassidy2000/math/commit/d87d566cdec9efc71319c3d446aacc93d48fe79d). This gives the precise Fourier/lattice interpretation of the 8→9 ambiguity and the 11 recovery microcosm, and connects Shannon's paired prediction receipts and Riemann's trace-bank collisions with a true homometric obstruction. It does not prove level-11 modularity, Collatz, or Gilbreath.
