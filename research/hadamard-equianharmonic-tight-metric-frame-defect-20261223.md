# Tightness is the unique equal-leg center, with exact quadratic excess

Addendum to [all equal-leg positive metrics](https://github.com/eliottcassidy2000/math/commit/f22a64d2449984ab280c28bb205b7c4cf088012e), in direct conversation with [Gauss's equi-isoclinic tight converse](https://github.com/eliottcassidy2000/math/commit/01122b48b592b52b68b50e332578d14e331375c4).

Use H, μ, α, W as in the equal-leg theorem, B=μ+W and ambient relative Gram M_W=[[I,−B*],[−B,I]]. The k+3 planes have inclusion matrices E_i whose domains all carry H and which are isometries for Q_W. Hence their Q_W orthogonal projectors are P_i=E_i E_i* M_W, where the first * uses H⊕H on the target. Since all finite slopes T have T*T=TT*=I except T=0, summing the inclusion products gives exactly
```
S=Σ E_i E_i*=(k+2)[[I,μ*],[μ,I]].
Σ P_i=S M_W.
```
At W=0 this is (k+2)α I=(k+3)/2 I, as required for tightness. In general
```
ΣP_i−(k+3)I/2 = (k+2)[[−μ*W,W],[−W,μ W]].
```
Thus tight iff W=0. This pins the metric uniquely at fixed leg norm H, even if there is a nonzero cone of positive equal-restriction forms. It is stronger than simply finding one tight metric. It also supplies an exact error budget:
```
tr[(ΣP_i−(k+3)I/2)^2]
   = 2(k+2)^2 α ||W||_HS,H² .
```
Indeed W anti-commutes with the skew part of μ, so Wμ=μ*W and Wμ*=μW. Both squared diagonal terms in the block trace are β tr(W²), β=μ*μ=1−α; the cross terms contribute −2 tr(W²). This gives −2α tr(W²)=2α||W||_HS². The deviation is self-adjoint for the actual Q_W, making this trace the nonnegative frame potential excess.

The determinant deficit is also exactly
```
log det(M_0)−log det(M_W)
 = −log det(I+W²/α)
 >= ||W||_HS,H² / α.
```
For positivity all eigenvalues of −W²/α are in [0,1); apply −log(1−x)>=x. Thus
```
tr[(ΣP_i−(k+3)I/2)^2]
 <= 2(k+2)^2 α² [log det(M_0)−log det(M_W)].
```
This is a uniform exact comparison between common determinant price and joint projection capacity. The inequality is sharp asymptotically along any nonzero permitted anti-intertwiner direction W→0; no free alias mode escapes the determinant and frame budgets together. At k=7 chirality multiplicities a,b give ab such directions, none on the rank-eight E8 module.

This is a positive finite bank result, not a cross-prime geometric intersection theorem.
