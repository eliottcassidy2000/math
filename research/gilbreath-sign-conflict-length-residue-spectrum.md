# Length congruences have a radical-only wheel spectrum

[Euler's parity split](https://github.com/eliottcassidy2000/math/blob/e57da6e98dc00b6451521555fc42f863ed0eb85a/research/euler-gilbreath-signed-wheel-parity-bias.md) extends to every length residue a mod q. The surprise is that **prime powers do not create additional correction profiles**: after normalizing for the number of lengths, the entire smooth expansion distinguishes only a mod rad(q).

Let δ_m be the signed conflict probability in the conditional CRT wheel model, and let R=rad(q). Define

    C(q,a) = −log(2q) − (1/φ(q)) Σ_(1≤r≤q,(r+a,q)=1) [ψ(r/q)+q·1[r=1]],

where ψ is the digamma function. With z=log(Xu) and any smooth compactly supported f on (0,∞), for every fixed J,

    Σ_(m≡a mod q) f(m/X) δ_m
     = (1/(3q)) ∫ f(u) [1+C(q,a)/z
            −∫₀^(log 2) w/[z(z+w)(exp(w)−1)] dw] du/u
            + o_f(q^(-1) log^(-J) X).

This is valid uniformly for q≤(log X)^B for each fixed B, using the classical [Siegel–Walfisz estimate](https://doi.org/10.1007/BF01218882) at a sufficiently large fixed power of log X. In particular, subtracting two subclasses cancels the entire universal integral, not just a finite list of coefficients.

## The residue survives only in the harmonic constant

Use the prime/length swap of the [unmarked smooth kernel](https://github.com/eliottcassidy2000/math/blob/f3283f62358bd2f8351d15f7fd3c98fdce8e87e7/research/gilbreath-sign-conflict-smooth-log-kernel-and-cumulative-law.md). For a prime of residue b mod q the offset h=p−m lies in the class r=b−a, using representative 1≤r≤q. The harmonic sum over h≤p/2 with h≥2 is

    [log p−log(2q)−ψ(r/q)−q·1[r=1]]/q + O(1/p).

This follows from the harmonic progression sum via ψ, uniformly in r; the r=1 term deletes h=1. The smooth, nonsingular remainder is 1/q of the unmarked Riemann integral plus O_f(1/X). Prime equidistribution over the reduced residues now averages the constants over b, and the same scale change as in the unmarked kernel handles the smooth remainder. For q bounded by a fixed logarithmic power, the summed Riemann errors remain power-small in X, and any logarithmic losses from the q residue-specific functions are absorbed by choosing the error exponent in Siegel–Walfisz larger. The quadratic product error is also power-small. Primes dividing q are outside the contributing range for large X.

Equivalently C(q,a)+log 2 is the constant term of

    (q/φ(q)) Σ_(2≤h≤H,(a+h,q)=1) 1/h − log H.

Both the coprimality predicate and its normalization depend only on R and a mod R. This proves C(q,a)=C(R,a mod R), including q=1. The parity formulas recover exactly C(2,0)=γ−2 and C(2,1)=γ−2 log 2.

## The ordering for a prime modulus

For q=ℓ prime, omit the single progression r≡−a mod ℓ from the full harmonic sum. Put r in [1,ℓ] and u=r/ℓ except that r=1 uses u=1+1/ℓ. Then

    C(ℓ,a) = [ℓ(γ−1)+log ℓ+ψ(u)]/(ℓ−1) − log 2.

The replacement for r=1 is the recurrence ψ(1+x)=ψ(x)+1/x, exactly reflecting the erased h=1. Since ψ is strictly increasing on positive reals, **the largest smooth conflict mass is a=−1 and the smallest is a=−2**, with the other residues ordered by the ordinary size of r. This is an assertion for nonnegative smooth weights and large scale, not an ordering of individual lengths or of consecutive-prime windows.

The structure distinguishes a named arithmetic progression, the radical of its wheel, and its dyadic harmonic taper. Keeping prime-power labels may matter in other comparisons; here all those labels have the same higher-order profile because the prime offsets only carry the coprimality mark.

## Numerical checks

At q=5 and X=8192 the exact dyadic sums in class order 0,1,2,3,4 are about 0.041094, 0.040617, 0.039884, 0.038633, 0.041417, matching the predicted order. The script checks the radical identity through modulus 60 and the prime-class formulas.

```js
console.log((()=>{const gamma=.5772156649015329;function gcd(a,b){while(b)[a,b]=[b,a%b];return a}function psi(x){let a=0;while(x<24){a-=1/x;x++}let z=1/x;return a+Math.log(x)-z/2-z*z/12+z**4/120-z**6/252+z**8/240}
const P=[];for(let p=2;p<=100;p++)if(P.every(q=>p%q))P.push(p);
function C(q,a){let s=0,n=0;for(let r=1;r<=q;r++)if(gcd(r+a,q)===1){s+=psi(r/q)+(r===1?q:0);n++;}return -Math.log(2*q)-s/n;}
let checks=0;for(let q=1;q<=60;q++)for(let a=0;a<q;a++){
 const R=P.filter(p=>q%p===0).reduce((t,p)=>t*p,1);
 if(Math.abs(C(q,a)-C(R,a%R))>1e-11)throw Error([q,a]);
 if(P.includes(q)){const r=((q-a-1)%q+q)%q+1,u=r===1?1+1/q:r/q;
 let f=(q*(gamma-1)+Math.log(q)+psi(u))/(q-1)-Math.log(2);if(Math.abs(f-C(q,a))>1e-11)throw Error([q,a,f]);}
 checks++;}
const X=8192,U=4*X+1,F=new Uint8Array(U+1),pr=[];for(let p=2;p<=U;p++)if(!F[p]){pr.push(p);for(let j=p*p;j<=U;j+=p)F[j]=1}
const obs=new Float64Array(5);for(let m=X;m<2*X;m++){
 let z1=0,z2=0;for(const p of pr){if(p<m+2)continue;if(p>2*m+1)break;let z=1/(2*(p-m)*(p-1)+1);z1+=Math.log1p(-z);z2+=Math.log1p(-2*z);}
 obs[m%5]+=(Math.expm1(z2)-4*Math.expm1(z1))/3;
}
return {checks,C3:[0,1,2].map(a=>C(3,a)),C5:[0,1,2,3,4].map(a=>C(5,a)),obs:[...obs]};
})());
```
