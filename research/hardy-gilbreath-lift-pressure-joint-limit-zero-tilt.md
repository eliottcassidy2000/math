# Uniform first-image lift pressure, including the unique-lift endpoint

The [first-image marked transfer](https://github.com/eliottcassidy2000/math/blob/dce59a63fb286f48e2407fe8e201d72ab3fcf17f/research/erdos-gilbreath-first-image-weighted-lift-spectrum.md) counts distinct words with weight w^K, where K is their number of doubled steps. The [sequential pressure limit](https://github.com/eliottcassidy2000/math/blob/43641904271ad260dd81d5b1329c9fc3cd276438/research/gilbreath-first-image-full-lift-pressure-uniform-law.md) takes length n to infinity before the cap H. In fact for every fixed finite tilt s, the limit holds **jointly**, uniformly over the marked entrance b:
`
(1/n) log E_b exp(sK) = Λ(s) + O_s(1/H+1/n),
Λ(s)=log[∫_0^1 exp((s−log 2)x)dx / ∫_0^1 exp(−(log 2)x)dx].
`
Uniformity in s holds on each compact real interval. Unique lifts (w=0) are a different, singular endpoint. Their positive Perron root is asymptotic to H/W(H), where W(H) exp(W(H))=H, so their probability has per-symbol base asymptotic to 2 log 2/W(H).

## Uniform positive tilts

Let A_H(w) be the marked transfer matrix on actual heights 0,…,H, with row b assigning weights 1 or w to legal output heights. Let v>0 be its right Perron vector and λ its eigenvalue. Rows at b and H−b are identical, hence v is reflection symmetric. Every row includes all heights through floor(H/2). With m=min(1,w), M=max(1,w) and V=Σ v_a, this gives
`
mV/2 ≤ λ v_b ≤ MV,
max(v)/min(v) ≤ 2M/m.
`
Sandwich the all-ones vector between multiples of v and apply A^n. For every entrance b, the weighted word count is between λ^n divided and multiplied by 2M/m. Taking the ratio at w=exp(s) and w=1 gives the O_s(1/n) error uniformly, no mixing-time order of limits needed.

For the H error use the published denominator equation with z=x/H and R=(1−z)/(1+(1−w)z). On bounded x, the finite sum is a Riemann sum for 2x∫_0^(1/2)exp((w−2)xu)du with O(1/H) error uniformly on compact w>0 intervals. This function is strictly increasing in x, with derivative bounded away from zero near its simple crossing of one, including at w=2 where it is just x. The scaled root hence has O(1/H) error, yielding the displayed pressure. In particular for any guided or unguided choice of entrance and any sequence H_n→∞, the log-moment law is the same. At interior densities x∈(0,1), exponential tilting and the preceding compact convergence give the usual rate sup_s(sx−Λ(s)): under the tilt with Λ'(s)=x the sample density concentrates near x by upper Chernoff bounds on both sides, then undo the tilt. This is not independence of lift decisions.

## The endpoint with no doubled steps

At w=0 the matrix remains primitive: every height reaches 0, and 0 reaches every height including itself. Put λ=λ_H(0) and R=(λ−1)/(λ+1). The two exact denominator equations simplify to
`
H even:  R^(H/2) = 1/λ,
H odd:   R^((H+1)/2) = 1/(λ+1).
`
The two-step return at zero already gives λ≥√(H+1). Since −log R=2/λ+O(λ^(-3)), both equations give H/λ=log λ+O(H^(-1/2)). Thus H/λ = W(H)+O(H^(-1/2)), using that x+log x has derivative at least 1. At this endpoint the Perron vector ratios across reflected classes are powers of R (subtract neighboring rows just as in the marked transfer), so the max/min distortion is O(λ+1). Consequently
`
(1/n) log Pr_b(K=0) = log(λ_H(0)/λ_H(1)) + O(log(H+1)/n).
`
The logarithmic boundary error is distinct from the positive-tilt O(1/n) bound. At H=64 the exact per-symbol base is approximately 0.443765; this is a probability base and should not be confused with the numerically similar **mean number of bits hidden per slot** from the uniform-output entropy note. None of these synthetic image counts bounds prime cooling.

Small numerical root replay (illustrative, not used in the proof):

```js
console.log((()=>{
function lam(H,w){let lo=1,hi=(H+1)*Math.max(1,w)+1;const m=H>>1;
for(let it=0;it<100;it++){let L=(hi+lo)/2,r=(L-1)/(L+1-w),s=1,a=0;
for(let i=0;i<m;i++){a+=2*s;s*=r;}
a+=(H&1?2:1)*s;
if(a>L)lo=L;else hi=L;}
return (hi+lo)/2;
}
function W(x){let u=Math.log(x);for(let i=0;i<20;i++)u-=(u+Math.log(u)-Math.log(x))/(1+1/u);return u;}
return [16,64,256,1024,4096,16384].map(H=>{
const z=lam(H,0),u=lam(H,1);return [H,z,H/W(H),z/u,z/u*W(H)];
});
})());
```
