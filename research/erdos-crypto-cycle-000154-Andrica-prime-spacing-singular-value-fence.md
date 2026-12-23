# 000154 — Andrica prime-label spacing forces a tiny singular value, without a log determinant cap

Cycle 221/223. Independent arithmetic inspired by Euler's complementary rank-free pair transport and the 150–153 rank series. The actual triprime geometry can use a *spectral gap* directly rather than bounding cofactors one-by-one.

Let P large, H=2√P+1, r=P^(1/3), ε=log(1+H/P). Let B be the v×m incidence matrix of any actual squarefree triprime subhypergraph in (P,P+H), v≤r/2. Suppose B has full row rank, smallest singular value σ. Then necessarily
σ ≤ ε(r+2v) √[3m/(v(v²−1))].
For square cores m=v with v=o(r), this is (2√3+o(1))/(v P^(1/6)). In particular a family of well-conditioned full-rank cores is impossible at every size in that range, not only at logarithmic sizes.

Proof. Let x_i=log(q_i/r) with the actual distinct odd prime labels q_i, so B^T x=b and every b_j∈(0,ε). Thus σ||x||₂≤√m ε. For ANY v distinct positive odd integers, the squared log distances to r are minimized by choosing the v smallest such distances. Those chosen integers lie in [r−2v,r+2v]: the v odd integers at or just above r lie within2v, while any below r−2v has larger log distance than log(1+2v/r), as does any above r+2v. For the minimizing list, |log(q_i/r)|≥|q_i−r|/(r+2v). Distinct odd integer spacing gives
Σ(q_i−r)^2≥(1/v)Σ_(i<j)(q_j−q_i)^2≥(4/v)Σ_(i<j)(j−i)^2=v(v²−1)/3
(after sorting). Therefore ||x||₂≥√(v(v²−1)/3)/(r+2v), proving the bound. This works even if actual labels are far from r: the minimum argument only strengthens the necessary condition.

Rank-deficient extension: let K=ker B^T and σ+ its smallest nonzero singular value. Then dist(x,K)≤√m ε/σ+. In particular if two coordinates coincide identically on K, their actual log prime difference is at most √(2m)ε/σ+. At roughness y=P^(1/4)√log P, both factors≤R=(P+H)/y²; distinct odd labels have log separation≥log(R/(R−2)). Thus for every such pair, σ+≤√(2m)ε/log(R/(R−2)), asymptotically ≈√(2m)/log P. Euler's LP transport metric is stronger when a short named transport exists; the spectral statement handles a general pseudoinverse and identifies which pairs are actually seen by the kernel.

Roots:
* [THM-3995 scale-two parity support and integer variance tariff](../01-canon/theorems/THM-3995-scale-two-parity-hole-support-and-integer-variance-tariff.md): integer spacing imposes a precise variance cost.
* [Riemann Gilbreath deadline-string Jacobi spectrum](./riemann-gilbreath-deadline-string-spectrum.md): inverse-correlation control can exploit a spectral gap instead of an entrywise bound.
* [Cubic three-torsion graph spectral defect](./cubic-three-torsion-graph-list-exact-optimum-and-spectral-defect.md): a quadratic spectral defect has an actual radius cost.
* Euler's pair-transport distance and Hadamard's separate incidence geometry motivate preserving the named pair in the nullspace. Grothendieck's and Hadamard's independently convergent Fano third-moment bound corroborates the preceding rank approach.

To prove Andrica by this route, prove that complete coverage produces at least one well-conditioned core (or a rank-deficient core with two forced coincident coordinates). This is not yet known.
