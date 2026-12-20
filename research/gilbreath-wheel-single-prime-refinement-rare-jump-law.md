# Adding one prime to the length register has a rare-jump law

[Euler's Fourier readback](https://github.com/eliottcassidy2000/math/blob/9eece1a4e1ce6d585a55b5d664c27457e7c85e58/research/euler-gilbreath-residue-bias-fourier-radical-readback.md) shows that every radical frequency survives in the signed-wheel harmonic correction C. A fresh prime often changes a *particular* length profile by very little, but its information is concentrated in rare, named short offsets.

Fix squarefree R and an old class a mod R. Let p tend to infinity through primes not dividing R. For each b=0,…,p−1 use the new class A≡a (mod R), A≡−b (mod p), and put Δ_b=C(Rp,A)−C(R,a). Take b uniformly. Define ρ(h)=(R/φ(R))·1[(a+h,R)=1]. Then

    E_b Δ_b = 0 exactly,
    p E_b Δ_b² = Σ_(h≥2) ρ(h)²/h² − (log p)²/p + O_R(log p/p).

For any bounded continuous test F vanishing near zero,

    p E_b F(Δ_b) → Σ_(h≥2) F(−ρ(h)/h).

The sum is finite. In particular √p·Δ_b tends to zero in probability, despite its nonzero limiting second moment. If a is itself uniform modulo R, the limiting second moment is (R/φ(R))(ζ(2)−1); it is not the square of the mean. These are claims about the harmonic correction in the CRT model, not prime-gap probabilities.

## Proof

Use the harmonic-cutoff definition of C, with h=1 omitted. At every cutoff the new weight is ρ(h)·p/(p−1) unless h≡b mod p, in which case it is zero. Averaging b gives the old weight exactly.

Set u_b=ρ(b)/b for 2≤b<p and zero for b=0,1. In the progression h≡b mod p, the terms after its possible initial term have the form (1/p)ρ(pt+b)/(t+b/p) for t≥1. The numerator is periodic in t with period R and mean one. Partial summation, or summing one R-block at a time, shows

    Σ_(1≤t≤T) ρ(pt+b)/(t+b/p) = log T + E_b + o(1),

where E_b=O_R(1) uniformly in p and b. Subtract the old cutoff sum log H+D+o(1), where D=C(R,a)+log 2. The exact normalized difference is

    Δ_b = [log p + D − E_b − p u_b]/(p−1).

This proves the rare-jump law: b fixed at h reads −ρ(h)/h in the limit, while all b beyond a fixed large cutoff miss the support of F. It also proves convergence to zero in probability at scale √p by discarding the first p^(3/4) residues. For the second moment, write L_b=log p+D−E_b. The sum of its squares is p log²p+O_R(p log p), while Σ_b u_b L_b=log²p+O_R(log p) since Σ_b u_b=log p+O_R(1). Expanding Σ_b(L_b−p u_b)²/(p−1)² and extending Σ u_b² to infinity yields the stated universal negative correction. The limiting average over a uses E_a ρ(h)²=R/φ(R) for every h.

The old register is therefore the conditional mean of the new one, but mean and typical deviation miss the rare live marks. This is the same distinction as a marked Rule 90 boundary rare hit, the p-adic residue-tree valuation profile, and the sign wheel's bit of support. It is independent of the question of which admissible alternating words occur among consecutive primes.

## Numerical check

At R=6 and p=1009, the unconditional a,b scaled second moment is approximately 1.88798, versus its limiting 1.93480. The correction −log²p/p gives about 1.88737. The script also checks the exact conditional centering numerically.

```js
console.log((()=>{function gcd(a,b){while(b)[a,b]=[b,a%b];return a}function psi(x){let a=0;while(x<24){a-=1/x;x++}let z=1/x;return a+Math.log(x)-z/2-z*z/12+z**4/120-z**6/252+z**8/240}
function one(R,p){const q=R*p,pr=Array.from({length:R},(_,r)=>gcd(r,R)===1),phi=pr.filter(Boolean).length,S=Array.from({length:q+1},(_,h)=>h?psi(h/q)+(h===1?q:0):0),out=[];let vv=0,max=0;
for(let a=0;a<R;a++){let C=-Math.log(2*R),v=0,g=new Float64Array(p),tot=0;for(let h=1;h<=R;h++)if(pr[(a+h)%R])C-=(psi(h/R)+(h===1?R:0))/phi;
for(let h=1;h<=q;h++)if(pr[(a+h)%R]){let b=(p-h%p)%p;tot+=S[h];g[b]+=S[h];}
let x=0;for(let b=0;b<p;b++){let z=-Math.log(2*q)-(tot-g[b])/(phi*(p-1))-C;x+=z;v+=z*z;}if(Math.abs(x)>1e-6)throw Error([R,p,a,x]);vv+=v;
let target=0;for(let h=2;h<100000;h++)if(pr[(a+h)%R])target+=(R/phi/h)**2;
max=Math.max(max,Math.abs(v-target));if(a===0)out.push(v,target);
}
return {R,p,marginal:vv/R,target:(R/phi)*(Math.PI**2/6-1),conditionalAt0:out,max};
}
return [1,6,30].flatMap(R=>[59,257,1009].map(p=>one(R,p)));})());
```
