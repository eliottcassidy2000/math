# Exact action budget for synthesizing an invisible two-shore grade

The [two-shore calculation](https://github.com/eliottcassidy2000/math/blob/a13095f24a380a6200cfa3f69ab49a03f2171086/research/automorphism-loop-two-unitriangular-shores-invisible-action-grades.md) separates action-ring digits from single group actions. The separation can be priced exactly: at the middle grade of two equal shores, the number of genuine actions needed for a nonzero invisible digit is the sum of its block ranks **plus two**, rounded up to an even number in characteristic two.

## Set-up and exact answer

Use A=UT_ℓ(F_p)×UT_ℓ(F_p) acting on H=Mat_ℓ(F_p) by X↦aXb⁻¹. In the tensor of the two action algebras, let U_r and V_s be the spaces of strictly upper matrix units of superdiagonal distances r and s, and put U_0=V_0=F_p I. A group action is a tensor (I+X)⊗(I+Y), with X,Y strictly upper (the right factor reads b⁻¹). Grade by r+s.

Fix a nonzero homogeneous leading target
```
M = Σ_(r=1)^(ℓ−1) M_r,     M_r∈U_r⊗V_(ℓ−r),
R = Σ_r rank(M_r : U_r^*→V_(ℓ−r)).
```
Allow arbitrary coefficients in F_p and arbitrary higher grades, but require every lower degree to cancel and the degree-ℓ component to equal M. The fewest genuine group actions in such a linear combination is
```
R+2                                if p is odd,
smallest even integer ≥R+2         if p=2.
```
The upper bound can achieve the target **exactly**, with no higher-degree errors.

## Lower bound: block flattening and two normalization digits

Flatten the entire linear combination as a matrix with the left algebra as row space and the right as column space. Order left grades r increasingly, and right grades by the complementary index ℓ−s increasingly. Components with r+s<ℓ vanish. For each grade pick a rank-size square minor of M_r. Putting the selected row and column sets together gives a block lower triangular matrix with those nonzero minors on its diagonal. The full flattening has rank q≥R regardless of the higher grades.

Also the identity-coordinate row and column of the full flattening are both zero: each pure one-shore term has degree at most ℓ−1, and the constant term is zero. In a sum of k genuine actions with nonzero weights, write the flattening as X diag(weights) Y^T, where the columns of X,Y are the two action vectors. Each such vector has identity-coordinate 1. Thus rank X and rank Y are both at least q+1: their spans contain the flattening column and row spaces, which have identity-coordinate zero, and also contain a vector with coordinate one. The rank inequality now gives
```
q ≥ rank X + rank Y − k ≥ 2(q+1)−k.
```
Hence k≥q+2≥R+2. In characteristic two all nonzero coefficients are one, and cancellation of the identity⊗identity coordinate forces k even.

## Upper bound: share the cancellation terms

Choose a rank decomposition M=Σ_(i=1)^R X_i⊗Y_i using homogeneous strictly upper factors. The sum of the R actions (I+X_i)⊗(I+Y_i) produces M plus the two pure terms and R copies of the identity. If there exist nonzero c_1,c_2 with c_1+c_2=−R, cancel those extras by adding just
```
c_1 (I − Σ X_i/c_1)⊗I  +  c_2 I⊗(I − Σ Y_i/c_2).
```
This applies for every odd p and for even R in characteristic two. In the remaining case subtract (I+ΣX_i)⊗I and I⊗(I+ΣY_i), then add (2−R)I⊗I, using three actions. These formulas also show why performing a separate four-term polarization for every mixed tensor is wasteful.

The largest required R over all targets is Σ_(r=1)^(ℓ−1) min(ℓ−r,r)=floor(ℓ²/4), attained by full-rank rectangular blocks. So the middle grade contains cubic many allowed coefficients but its worst-case synthesis budget is quadratic, with the exact two-action normalization overhead and the binary parity correction. This is a finite tensor-action statement, not a claim that the synthetic combination itself is an automorphism or that it gives a tower loop.
