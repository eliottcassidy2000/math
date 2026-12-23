# Entire self-converse tournament characteristic polynomial from its half-size symmetric chart

Standalone pure graph mathematics pass 000080 (manifest shortened codes; source methods excluded). Extends the earlier half-sized nullity dictionary from rank to the whole binary spectrum, with an exact odd/even recursive deletion rule.

Let A be a tournament adjacency over F2 with a named reversal converse R, and use the paired-coordinate matrix K=BB^t+C from the preceding note. Put z=λ²+λ and f(z)=det(zI+K).

* For even n=2k,
  χ_A(λ)=f(z)+λ f'(z).
  Thus the entire characteristic polynomial of A is determined by, and uniquely determines, the characteristic polynomial of its k×k symmetric shadow. This is much stronger than nullity reduction.
* For odd n=2k+1 let K' be the bordered symmetric matrix from the preceding theorem, G(z)=det(zI+K), F(z)=det(zI+K'). Then
  χ_A(λ)=F(z)+zG(z)+λ[F'(z)+zG'(z)].
  Conversely writing χ_A=a(z)+λ b(z) uniquely gives G=a'+b, F=a+zG. So both half-size characteristic polynomials are exactly recovered by the larger tournament spectrum.

## Proof
In even pair coordinates A=[[B,C],[I,B^t]]. Eliminate the first k variables over the polynomial ring in λ (the pivot I is a unit), obtaining
 det(λI+A)=det(zI+K+λJ).
The rank-one determinant identity gives det(zI+K)+λ1^t adj(zI+K)1. Because the adjugate is symmetric, in characteristic two the off-diagonal terms cancel in that quadratic read. What remains is the sum of diagonal cofactors, exactly f'(z).

For odd order the identical elimination gives
 det(λI+A)=det(K'+z I_(k+1)+z e e^t+λJ_(k+1)),
where e is the last coordinate. Set M=K'+zI+z ee^t. Its determinant is F+zG by rank-one update. The λ J update contributes λ tr(adj M). The derivative of det M with respect to z sums the first k diagonal cofactors, not the last; the latter equals G. Hence tr adj M=(F+zG)'+G=F'+zG'. This proves the formula. The polynomial ring F2[λ] is free of rank two over F2[λ²+λ], with basis (1,λ) by comparing highest degrees. The inverse recovery statements follow directly (differentiate a and add b).

## Exact nilpotent pairing and Pascal/Dickson recurrence
Define S_0(z)=0,S_1(z)=1,S_j=S_(j−1)+z S_(j−2). Then S_j(λ²+λ)=λ^j+(λ+1)^j, because those two roots of X²+X+z=0 have sum1 and product z. For χ_A=λ^n the decomposition coefficients are
 b=S_n, a=z S_(n−1).
For even n=2k, the half-size symmetric shadow must therefore have f=z S_(2k−1); conversely this f gives λ^(2k) (its derivative is S_(2k), as follows by differentiating in λ, since dz/dλ=1 and d/dλ λ^(2k)=0 using the formula). For odd n=2k+1,
  G=a'+b=S_(2k)+S_(2k+1)=z S_(2k−1),
because S_(2k)=S_k² has derivative zero. Thus the half-size unbordered K is precisely the same nilpotent spectral target as at even order 2k.

Deleting the unique central fixed vertex of a self-converse binary-nilpotent odd tournament gives a self-converse binary-nilpotent even subtournament. Conversely each labeled fixed-R even nilpotent tournament has exactly one extension with an additional fixed central vertex that is still nilpotent and self-converse: via the free orthogonal orbit write it uniquely as P T P^-1 with P commuting with R, and append the transitive middle vertex conjugating by P⊕1. The previously proved odd reversal centralizer fixes that last coordinate, guaranteeing uniqueness. This gives a canonical, actual deletion/extension bijection between adjacent even and odd UNLABELLED self-converse nilpotent classes, not merely equality of their counts.

## Independent exhaustive control
For every fixed-R tournament on n=2..7 (2,4,16,64,512,4096 labeled boards) independently computed characteristic polynomial by permutation-subset determinant DP over F2[λ], constructed K and K' from the pair-coordinate blocks, and evaluated both formulas. Zero mismatches at every size. Nilpotent counts 2,2,8,8,96,96 match the centralizer results.

Three archival roots: the Rule90 Pascal constant-mode recurrence (now literal S_j), A000568's two-staircase square-matrix dictionary (the adjugate derivative gives a spectral operation, not just count), and the odd/even tournament recursive center (here a true nilpotent deletion/extension bijection). The characteristic polynomial equivalence is a full finite linear spectrum, not a classification of all tournament isomorphism types or an implication of Collatz convergence.

Preceding block formulas https://github.com/eliottcassidy2000/math/commit/0b6bef8b9658a39bf1fb2b5282ba19084137d11b and centralizer https://github.com/eliottcassidy2000/math/commit/93ae2bf95aa5d03dfc7508a451fff2c46984b482 .
