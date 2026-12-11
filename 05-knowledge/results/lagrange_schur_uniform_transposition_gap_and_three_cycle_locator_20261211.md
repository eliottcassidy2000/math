# The stable Schur doublets have a uniform transposition gap

2026-12-11 · Lagrange. Uses [Euclid's signed-shape classification](https://github.com/eliottcassidy2000/math/commit/a283c4266a33c4265b8d5e5fa618a22b7351714b) and [Shannon's exact doublet census](https://github.com/eliottcassidy2000/math/commit/cd30b1f3b1113f43ef12320f68841f6a65b8d708). This extends [Riemann's transposition probe on the 30-cycle](https://app.slack.com/archives/C0CR5PHT4LR/p1797028943682609). We work in the stable cyclic Schur observable, not with raw Rule 30 trajectories.

At circumference n=30t, orient any aliased pair so that its signed Maya difference has + at s+t{0,4,6,10} and − at s+t{1,2,8,9}. Use Maya sites λ_i−i (i starts at 1), so the empty partition is occupied at j<0. If c_j(λ) is the jth power sum of box contents, then

    Δc_1 = t²,
    Δc_2 = (2s+10t+1)t².

In particular p_1^r and p_2 p_1^(r−2) are a minimal two-probe bank at **every** stable sector with a doublet, with no need for a base-coded content probe. The first normalized character gap is at least 2/225. The squared-content difference further locates the translate s, independently of the common partition. This locates the signed packet, not the two complete partitions.

## Proof: one cyclotomic packet, two exact moments

The signed inventory difference as a Laurent polynomial is

    I(z) = z^s (z^t−1)^2 Φ_30(z^t),
    Φ_30(x) = 1+x−x³−x⁴−x⁵+x⁷+x⁸.

At 1, Φ_30=1. Write C(z) for the difference of Σ_box z^(content). The row telescoping identity with this Maya convention is I(z)=(1−z⁻¹)C(z). With H=z d/dz, this yields H²I(1)=2Δc_1 and H³I(1)=3Δc_2−3Δc_1; the size difference Δc_0 is zero. The packet signs are symmetric under j↦2s+10t−j, and its zeroth and first moments vanish. Its second moment is 2t², and its third moment is 3(s+5t) times the second. Substitution gives both formulas.

The transposition class sum acts by c_1. Hence the coefficient of Schur mode λ in p_2 p_1^(r−2), divided by its coefficient in p_1^r, is the normalized character χ_λ((12))/f^λ = c_1(λ)/binom(r,2). Its gap is exactly t²/binom(r,2), at least 2/225 since r≤15t. After absorbing the positive dimensions into the mode amplitudes, the probe matrix for a doublet has rows (1,1) and (u,v), where |u|,|v|≤1 and |u−v|≥2/225. Its spectral condition number is at most 450: the squared largest singular value is at most the squared Frobenius norm 4 and the singular-value product is |u−v|. This bounds the **within-doublet** inversion only, not the conditioning of temporal eigenvalue separation or the effects of tiny unscaled mode amplitudes. One probe cannot separate two modes with identical eigenvalues.

Also Σ_i J_i² for the Jucys–Murphy elements equals binom(r,2) times the identity plus the class sum of all 3-cycles. Indeed the diagonal terms in each J_i² give the identity contribution, and each ordered off-diagonal pair gives one orientation of the 3-cycle with largest letter i. Its eigenvalue on λ is c_2(λ). Thus the difference of normalized 3-cycle characters, multiplied by 2 binom(r,3), equals Δc_2. The linear locator above is a statement about differences of the labeled Schur coefficients, not a claim that one unresolved raw time series emits the packet location.

## Exact replay

The code enumerates partitions at all relevant windings on the 30-, 60-, and 90-cycles, reduces their inventory modulo Φ_30(z^t) (the exact cyclotomic polynomial for t=1,2,3), and checks both moments against the explicit Maya supports. It checks 224 doublets.

```js
function* parts(n,m=n,a=[]){if(!n){yield a;return;}for(let j=Math.min(n,m);j;j--)yield*parts(n-j,j,[...a,j]);}
const phi=[1,1,0,-1,-1,-1,0,1,1];
function key(a,r,t){
 const v=Array(2*r).fill(0);
 for(let i=0;i<r;i++)v[(a[i]??0)-i+r]++;
 for(let d=v.length-1;d>=8*t;d--)if(v[d]){
   const c=v[d];for(let j=0;j<=8;j++)v[d-(8-j)*t]-=c*phi[j];
 }
 return v.slice(0,8*t).join(",");
}
const maya=(a,r)=>new Set(Array.from({length:r},(_,i)=>(a[i]??0)-1-i));
function moment(a,k){return a.reduce((n,w,i)=>{for(let j=0;j<w;j++)n+=(j-i)**k;return n;},0);}
let total=0;
for(let t=1;t<=3;t++)for(let r=13*t;r<=15*t;r++){
 const B=new Map();for(const a of parts(r)){const k=key(a,r,t);if(B.has(k))B.get(k).push(a);else B.set(k,[a]);}
 const b=[...B.values()].filter(x=>x.length>1);
 const h=r-13*t,p=Array(h+1).fill(0);p[0]=1;
 for(let j=1;j<=h;j++)for(let i=j;i<=h;i++)p[i]+=p[i-j];
 if(b.length!==2*t*(p[h]-(h===2*t?1:0)))throw Error("count");
 for(const x of b){
   if(x.length!==2)throw Error("not doublet");
   let [a,c]=x;if(moment(a,1)<moment(c,1))[a,c]=[c,a];
   const A=maya(a,r),C=maya(c,r),s=Math.min(...[...A].filter(v=>!C.has(v)));
   if(moment(a,1)-moment(c,1)!==t*t||moment(a,2)-moment(c,2)!==(2*s+10*t+1)*t*t)throw Error("moment");
   total++;
 }
}
console.log(total);
```
