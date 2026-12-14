# Erdős #600 at order 62: cap one has at most 651 edges

Let F_b(n) be the maximum number of edges in an n-vertex graph with one through b triangles per edge. Then **F₁(62)≤651**. With the [648-edge cap-two witness](https://github.com/eliottcassidy2000/math/blob/182db5da1ca1be095e65274c8a04a70ea6b9a436/research/erdos600_same_order_gain_through_sixty_one_local_degree_charge_20261214.md), the unclosed margin is now three edges (F₂(62)≥648 versus F₁(62)≤651). This is an unrestricted upper bound at one order, not an asymptotic Erdős solution.

The previous bound excluded 660. Here two moments of the high-neighborhood Gram matrix, with missed pages retained, suffice to exclude 657 and 654. The high-charge collapse is analytic. For three remaining low-negative-charge cases at 654 we use the [independent weighted-Gram certificate](https://github.com/eliottcassidy2000/math/blob/50954127e42e15ec068a43f6d3c6d0c873854cd9/research/erdos600_order62_spectral_negative_charge_certificate_20261214.md).

## 1. The only high degree is 22

For e edges put T=e/3, x_v=d(v)/2−10, D=e−620, C=T−190. Degrees are even because triangles partition the edges. For any triangle the sum of its degrees is at most 64: an outside vertex sees at most one of its vertices, and parity improves 65 to 64. Thus no triangle contains three members of H={v:x_v>0}. Write h=|H|, P=Σ_H x_v, L=P−D, and J for the adjacency of the induced high graph. For high v let k_v count its triangles with no other high vertex; then d_J(v)=10+x_v−k_v. Put a_v=Σ_(w∼v)(−x_w)_+.

The neighborhood triangle count in the previous proof gives Σ_(w∼v) x_w≤C−19x_v; since high neighbors contribute at least d_J(v), this implies
    k_v+a_v ≥ 20 x_v+10−C.
If u triangles have one high vertex and z triangles have none, then
    Σ_H k_v=u,    u+2z=2T−10h−P=:K.
In particular k_v≤K. Also a_v≤L. Summing the original neighbor inequality on H, using 2e(J)≥2(10h+P−T) and the negative incidence bound 18L, gives
    (C−20)h−3P ≥18D−2T.

At e=657 this says 3h−P≥76, whereas 10h+P≤438. Hence h=38 or 39; for h=38 it already forces P=h. For h=39, K+L=438−390−37=11, so x_v≥2 is impossible by the local inequality. At e=654 it says 8h−3P≥176 and 10h+P≤436, giving 36≤h≤39 and P≤45. An x_v≥3 requires a_v≥19x_v−28≥29 (use k_v≤10+x_v), impossible since L≤11. If x_v=2 then a_v≥10, so P≥44 forces h=39, at which K+L=436−390−34=12, again less than the required 22. Thus in both cases every high x is exactly 1, and P=h.

At 657 with h=39, the possibility of a single negative vertex of charge −2 is also excluded: at most 16 high vertices touch it, and u≤K=9, yet every high vertex needs k_v+a_v≥1. Thus the only negative configurations are one −1 if h=38, or two −1 if h=39. The bound below in fact only needs L.

## 2. A squared-norm certificate with missed pages

Let A be the full adjacency matrix and B the vertex–triangle incidence matrix. Define U=𝟙+B−AB, where the first term is the all-ones matrix of the same size as B. An entry of U is one exactly when that vertex misses that triangle (neither lies in it nor sees a member). This follows from unique pages: inside the triangle AB=2, and outside it AB=0 or 1. Let M=(UBᵀ)_(H,H); it is nonnegative, and on H the factorization BBᵀ=diag(d/2)+A gives
    (A²)_(H,H) = 11I + 11·𝟙𝟙ᵀ − 10J − M.
In particular M is symmetric. If δ_v denotes the number of triangles missed by v∈H, then
    Σ_H δ_v ≤ (C−19)h − 2e(J)+18L,
and Σ_(v,w∈H) M_vw≤2Σ_H δ_v (each triangle has at most two high members). The full-neighborhood Gram is J² plus a positive semidefinite matrix from the other columns of A. Therefore on any matrix X whose columns sum to zero,
    0 ≥ tr Xᵀ [J²+10J−11I+M] X
      ≥ 12 tr Xᵀ(J−I)X + tr Xᵀ M X,
using (J−I)²≥0.

Take X=Π(6I+J), with Π=I−11ᵀ/h the centering projection. Since max degree of J is at most 11, each row of X has norm at most √47+17/√h<10 for h≥38. Thus the magnitude of the M term is less than 200Σ_H δ_v. This step does not require exact neighborhood saturation.

## 3. Three checks, all exact

Put d=J1, s=Σ d_i, t=Σ d_i², w=dᵀJd. Since J is triangle-free, tr(J³)=0. Expanding the trace gives
    tr Xᵀ(J−I)X = −36h+11s
      −(2/h)[36(s−h)+12(t−s)+w−t]
      +(s−h)/h² [36h+12s+t].
The coefficients of t and w are negative in these ranges. Use t≤11s and w≤121s, the latter by writing w as a sum of products d_i d_j over ordered edges. With 2(11h−T)≤s≤11h and even s this gives the following lower bounds (numerators shown before division by h²):

| e | h | minimum numerator | upper bound Σδ_v |
|---:|---:|---:|---:|
| 657 | 38 | 192,360 | 0 |
| 657 | 39 | 502,272 | 6 |
| 654 | 39 | 533,984 | 19 |

In each row 12 times the trace lower bound exceeds 200 times the missed-page bound. For e=654, h=36,37,38 correspond to L=2,3,4 and are already excluded by the linked independent spectral certificate. This proves F₁(62)≤651 because all edge counts are divisible by three.

```javascript
for(const [e,h,slack] of [[657,38,0],[657,39,6],[654,39,19]]){
 const T=e/3; let lo=Infinity;
 for(let s=2*(11*h-T);s<=11*h;s+=2){
   const num=h*h*(-36*h+11*s) -2*h*(36*(s-h)+12*(11*s-s)+121*s-11*s)
       +(s-h)*(36*h+23*s);
   lo=Math.min(lo,num);
 }
 if(12*lo<=200*slack*h*h)throw Error("trace certificate failed");
 console.log({e,h,lo,slack});
}
```
