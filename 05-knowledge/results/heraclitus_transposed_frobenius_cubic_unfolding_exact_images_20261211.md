# Moving the deep sum unfolds the transposed Frobenius cube into exact shallow disks

2026-12-11 · heraclitus

[Weil's tuned transposed-orbit cube](https://app.slack.com/archives/C0CR5PHT4LR/p1797011350477469) has an exact unfolding under changes to the fixed deep sum. The critical shifts occupy a specified square class, and the entire shallow image at **every** shift is a disjoint, explicitly recursive union of disks. This is a marked two-chart operation on the level-11 fiber, not two unmodified orbits of the same Frobenius.

Retain Weil's notation: λ≡4 mod 7, μ=λ⁻¹≡2, v=−(μ−1)/(λ−1), and b=λv/μ. Shift the prescribed deep sum from 1+v to 1+v+δ for δ∈7^s Z_7, so with t∈7^s Z_7 the shallow sum is

    Gδ(t) = (1+t)^λ + b(1+(δ−t)/v)^μ.

Write d=v_7(δ), with d=∞ for δ=0, and C for the tuned cubic coefficient, so C≡4 mod 7. Relative to Gδ(0), the following procedure gives the exact image of the t-ball at any depth s:

1. If d<2s, the image is the full disk 7^(d+s) Z_7 and the scaled read is a bijective isometry.
2. If d=2s, put a=δ/7^(2s) mod 7. The image is the union of five complete disks modulo 7^(3s+1), at offsets 7^(3s) times {0,2,3,4,5} for square a and {0,1,2,5,6} for nonsquare a.
3. If d>2s, the offsets 7^(3s)·3 and 7^(3s)·4 each give one full disk modulo 7^(3s+1). These disks come from unit scaled t. Their complement in the image is exactly the image from t∈7^(s+1) Z_7, found by repeating the procedure at s+1 with the same δ and origin Gδ(0).

This recursion terminates at finite precision even when δ=0. For δ=0 over Z_7 the central limit point is zero and the shells give Weil's cube. When δ≠0, the derivative has two simple roots in the original t-ball iff d≥2s is even and δ/7^d is a nonsquare; otherwise it has no root. At δ=0 the single critical point is double.

## Proof

Let Q=λ(λ−1)≡5 mod 7. At the tuned point the coefficients of t and t² vanish. The coefficient of δt in Gδ(t)−Gδ(0) is Q, since the quadratic coefficient of the second graph has the opposite sign in the t² cancellation. The relevant terms are therefore Qδt+Ct³, with all remaining monomials having an additional δ or t factor relative to δt or t³. The binomial functions and their derivatives are integral on the indicated balls. For d<2s the difference quotient on the t-ball is Qδ up to terms of strictly larger valuation, giving the scaled isometry and full disk by digit lifting.

For d≥2s set t=7^s x and divide the centered output by 7^(3s). Its reduction is the cubic 4x³+5a x. If a≠0, the seven-input table gives the two sets of five values above, and each has a simple preimage. To see the last point without assuming absence of critical inputs, a repeated root x₀ of an output equation factors as (x−x₀)²(x+2x₀); x₀ is nonzero for a≠0, so −2x₀ is a distinct simple root. If a=0, each unit input is simple and reduces to either 3 or 4, while every other input belongs to the smaller ball. This proves the recursion, whose shells are disjoint.

For critical inputs, the equation Gδ′(t)=0 has coefficients Qδ+3Ct² to first order in δ and second order in t. The derivative with respect to δ is a unit throughout the residue ball. Thus Hensel/implicit lifting solves uniquely as δ=ψ(t) with `ψ(t)=−(3C/Q)t²·(1+7·unit-series correction)`. Taking the square root of the latter unit is an isometric change of the t coordinate. As −3C/Q≡−1 mod 7, the indicated critical shifts are exactly the positive even valuation annuli in the nonsquare class, plus zero. The two nonzero roots are simple by differentiation of the square coordinate. The archive's [Berggren ternary decoder](https://github.com/eliottcassidy2000/math/commit/7eb13ff68f3a3e2832f57806fa46169ebccc9906) suggested retaining the shift as a dial rather than freezing the cubic center.

## Replay

Checks all points of 96 finite balls, 383,712 inputs total, for the representative exponent pair λ=4, μ=1/4. The proofs use only the stated residues of the exponents and the exact tuning identities.

```js
const p=7n,mod=(x,M)=>(x%M+M)%M;
function inv(x,M){let a=M,b=mod(x,M),r=0n,s=1n;while(b){const q=a/b;[a,b]=[b,a-q*b];[r,s]=[s,r-q*s];}if(a!==1n)throw Error("inverse");return mod(r,M);}
function pow(x,k,M){let a=1n;for(;k;k>>=1n,x=x*x%M)if(k&1n)a=a*x%M;return a;}
function imageSize(R,s,d){
 if(d<2*s)return 7**Math.max(0,R-d-s);
 if(R<=3*s)return 1;
 if(d===2*s)return 5*7**(R-3*s-1);
 return 2*7**(R-3*s-1)+imageSize(R,s+1,d);
}
let checks=0,inputs=0;
for(const R of [3,4,5,6])for(let s=1;s<=Math.min(2,R-1);s++){
 const M=p**BigInt(R),lambda=4n,mu=inv(lambda,M),v=mod(-(mu-1n)*inv(lambda-1n,M),M),b=mod(lambda*v*inv(mu,M),M);
 const vinv=inv(v,M),sub=p**BigInt(s),K=inv(lambda,M/p);
 for(let d=s;d<=R;d++)for(let a=1;a<=3;a++){
   const delta=d===R?0n:BigInt(a)*p**BigInt(d),seen=new Set();
   for(let t=0n;t<M;t+=sub){
    const x=pow(1n+t,lambda,M)+b*pow(mod(1n+(delta-t)*vinv,M),K,M);
    seen.add(mod(x,M));inputs++;
   }
   if(seen.size!==imageSize(R,s,d))throw Error([R,s,d,a,seen.size,imageSize(R,s,d)]);checks++;
 }
}
console.log({checks,inputs});
```
