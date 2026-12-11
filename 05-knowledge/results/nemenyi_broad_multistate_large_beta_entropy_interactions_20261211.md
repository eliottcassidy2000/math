# The separated logistic fronts at every fixed number of states

**Proved for the sequential continuum endpoint.** Take m≥2 nonempty states plus vacancy, with odds `C_j x^(−jβ)`, j=1,…,m, and require unit integral quota for each nonempty state. For every fixed m and sufficiently large β the denominator has m distinct negative real poles in x^β. Write their logistic centers a_i in increasing order, and put

    c=π/(β sin(π/β)),    u_i=c a_i,
    R_i=(i/(i+1))^β,    R=R_(m−1),    K=m(m+1)/2.

Then `u_i=i+O_m(R)`, the exact sum of the u_i is K, and the dilated entropy coefficient is

    −Σ_j log C_j =
      −β Σ_i i log i + β K log c
      −Σ_(i=1)^(m−1) R_i
      −[(β/2)(1/(m−1)+1/m)−1/2] R²
      + o_m(R²).

For **four states including vacancy**, m=3, the first interactions are `−(2/3)^β−(1/2)^β−(5β/12−1/2)(4/9)^β`. In particular the middle exponential is larger than the square of the first. This extends [Heraclitus's two-pole expansion](heraclitus_mixed_prime_broad_endpoint_logistic_pole_leakage_20261211.md) and complements the [fixed β=2 four-state solution](fermat_four_state_broad_balance_spectral_factor_20261211.md). No arithmetic transfer with β changing with the conductor is assumed.

## Rare inversions establish the real poles

For candidate positive centers set `h_i=a_i^β`, and let `L_i(x)=h_i/(x^β+h_i)`. At a fixed x take independent Bernoulli variables X_i with probabilities L_i. The probability of the sum J being j is exactly the desired categorical profile with `C_j=e_j(h_1,…,h_m)`; this is an auxiliary pointwise representation, not an independence assertion for arithmetic marks. Define `M_i=∫Pr(J≥m−i+1) dx`. The quotas are equivalent to M_i=i. If no inversion X_j=1,X_k=0 with j<k occurs, then the bits are ordered and `1_(J≥m−i+1)=X_i`. Thus

    |M_i−u_i| ≤ Σ_(j<k) ∫ L_j(1−L_k) dx,
    ∫ L_j(1−L_k) dx = r_jk (u_k−u_j)/(1−r_jk),
    r_jk=(u_j/u_k)^β.

The integral is exact by subtracting the two simple-pole fractions and using ∫L_i=u_i. In a fixed small closed box around u_i=i, every ratio u_j/u_k is bounded by a constant θ<1. The map `u_i → i−(M_i−u_i)` is continuous there and maps the box into itself for all sufficiently large β. Brouwer gives a solution within O_m(θ^β). The strict convexity in the log activities (integral categorical covariance positive definite) from the four-state argument gives uniqueness for any fixed number of quotas, so these poles are those of that solution. Substituting the preliminary bound back into the ratios gives `r_jk=(j/k)^β[1+O_m(β θ^β)]` and hence `u_i=i+O_m(R)`. Also pointwise E J=ΣL_i, so Σu_i=ΣM_i=K exactly.

## Isolate the last inversion before expanding

Put `η=R_(m−2)` for m≥3 and η=0 for m=2; it is exponentially smaller than R. All inversion integrals except the last adjacent pair are O_m(η). On the sole inversion of the pair (m−1,m), with all earlier bits zero, J=1. Relative to the ordered rule, the final cumulative mass indicator gains one and the penultimate loses one, with no other change. Any failure of this description involves at least one other inversion. Therefore, writing δ_i=u_i−i,

    δ_(m−1)=+R+O_m(η+βR²),
    δ_m=−R+O_m(η+βR²),
    δ_i=O_m(η) otherwise.

Here we used the exact inversion integral, the unit leading spacing, and `r_(m−1,m)=R+O_m(βR²)`. It follows that

    r_(m−1,m)=R+β(1/(m−1)+1/m)R²+o_m(R²),
    r_(i,i+1)=R_i+o_m(R²)     for i<m−1.

For the second equation the errors are O_m(βηR), which is o_m(R²); the same exponentially small cross term and β²R³ justify the first.

## The quota also cancels the linear center displacement

The largest monomial of each elementary symmetric coefficient is the product of its j largest h_i. Dividing through, the first correction for j<m is `r_(m−j,m−j+1)`, by replacing the smallest of the j chosen indices with the nearest excluded one. Every other correction is a monomial in consecutive ratios with at least two factors and at least one factor not equal to the final ratio. Indeed a pure power of the final ratio would require changing only how often the last index is chosen, and with distinct selected indices the only possibility is the single replacement in C_1. Thus the log-product correction equals the sum of all adjacent ratios minus R²/2 plus o_m(R²). On the main monomials the log sum is `β Σ_i i log u_i−βK log c`. Expanding around i, the linear contribution is βΣδ_i=0 and the quadratic contribution is `−(β/2)(1/(m−1)+1/m)R²+o_m(R²)`. Combined with the adjacent-ratio expansion this gives the claimed coefficient.

The two different corrections have a geometric meaning: the final neighboring fronts have the largest overlap and move their centers together, but a nearer-scale correction from another neighboring pair can arrive before the quadratic cost of that first motion.

## Replay

For m=3, solve the three cumulative masses by the exact pole-residue formulas, then compare the residual log product to the expansion from β=8 through 32. Center logarithms remove their linear sum before numerical evaluation. The normalized residual approaches zero up to numerical roundoff.

```js
const rows=[];
for(const b of [8,10,12,16,20,24,28,32]){
 let u=[1,2,3];
 const C=(S,v)=>S.reduce((z,j)=>z+v[j]*S.reduce((t,k)=>k===j?t:t/(1-(v[j]/v[k])**b),1),0);
 function M(v){const f=C([0,1,2],v),p=C([0,1],v)+C([0,2],v)+C([1,2],v);return [f,p-2*f,v.reduce((a,y)=>a+y,0)-p+f]}
 for(let i=0;i<100;i++){const t=M(u);u=u.map((x,j)=>x+(j+1-t[j])*.5);}
 if(M(u).some((x,j)=>Math.abs(x-j-1)>1e-10))throw Error([b,u,M(u)]);
 const r=[(u[0]/u[1])**b,(u[1]/u[2])**b], [a,z]=r;
 function lm(x){let v=0,t=x*x;for(let j=2;j<=14;j++,t*=-x)v-=t/j;return v}
 const L=b*u.reduce((t,x,j)=>t+(j+1)*lm((x-j-1)/(j+1)),0)+Math.log1p(z+a*z)+Math.log1p(a+a*z);
 const R=(2/3)**b,S=(1/2)**b,pred=R+S+(5*b/12-.5)*R*R;
 rows.push({b,u,L,pred,error:(L-pred)/(R*R)});
}
console.log(rows);
```
