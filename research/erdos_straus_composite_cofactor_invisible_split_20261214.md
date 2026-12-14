# Exact companion minimum can survive a composite cofactor

Contrast [the 11/23 equality test](https://github.com/eliottcassidy2000/math/commit/08b22aa263ef0feec9e7f6aa8eea57843001622e) with the [hard 131/263 paired baseline](https://github.com/eliottcassidy2000/math/commit/ee0c80fc2ab7d02ff320e3e121ed2f87a383ad64). A prime normalized cofactor is sufficient for the grouped minimum, but it is not necessary in general. The distinction is the support of the marked residue box.

At r=263 fix X=CU with C=2·3·131=786 carrying the exact valuations at those primes, U coprime to C, and P≡−1 mod r. Then U≡22 mod r. Define A(v) as the number of tuples (s,a,b,c)∈{-1,0,1}^4 for which
    P^s 2^a 3^b 131^c v ≡ −1 mod 263.
It satisfies A(v)=A(1/v). If U=V W with distinct primes, and v≡V, u≡U, the full count equals the grouped minimum plus
    A(v)+A(u/v)+A(v²/u).
Proof: the six extra centered ratios are V, W, V/W and their inverses; each inversion pair of ratios contributes A of its representative. Integer ratios remain different even if two residue labels coincide.

Exactly 196 of the 262 possible nonzero v cause no increase at 263. The numbers of phases for increments 0,1,2,3,4,5,6,8,10 are 196,12,8,28,4,2,4,4,4. The residue v=13 is one of the invisible splits. The hard-class input P=476107178401 has X_131=3·39675598211 and X_263=786·13·11648737; P and the nontrivial factors listed are prime. Its paired full counts are (1,3), so the minimum survives in a genuinely composite chart. Trial division suffices for the prime checks.

Conditionally, infinitely many such inputs exist with the same private factor 13: require exact v_13(X_263)=1 in addition to the baseline CRT conditions and apply Dickson to P and the two remaining cofactors. At 13 the other numerator is a unit because 13 does not divide the offset difference 132. The baseline local admissibility proof is unchanged elsewhere. Thus both prime and composite normalized cofactors can attain the sharp companion lower bound on the same original phase.

## A finite ceiling on invisible complexity

More generally, assume a fixed minus phase P≡−1 mod r and cofactor residue U≠±1. If τ(U)>φ(r)/2, two different divisors of U coincide modulo sign. Their centered ratio is not 1 or U^±1. Its residue is ±1, so the P sign supplies an extra physical solution. Therefore equality to the grouped bound forces τ(U)≤φ(r)/2, even in rows with many invisible two-prime splits. This follows by keeping actual divisor addresses in the residue comparison, rather than confusing coincidence of images with coincidence of rational factors.

```js
const r=263, p=476107178401n;
function prime(n){if(n<2n)return false;for(let q=2n;q*q<=n;q++)if(n%q===0n)return false;return true}
if(![p,39675598211n,11648737n].every(prime))throw Error('primality');
const s=(x,e)=>{let a=1;for(let i=0;i<(e%262+262)%262;i++)a=a*x%r;return a};
let B=[1];for(const q of [262,2,3,131])B=B.flatMap(b=>[-1,0,1].map(e=>b*s(q,e)%r));
const A=v=>B.filter(b=>b*v%r===262).length;
const H={};for(let v=1;v<r;v++){const t=A(v)+A(22*s(v,-1)%r)+A(v*v*s(22,-1)%r);H[t]=(H[t]||0)+1}
if(JSON.stringify(H)!==JSON.stringify({0:196,1:12,2:8,3:28,4:4,5:2,6:4,8:4,10:4}))throw Error('histogram');
for(const [m,f,w] of [[131n,[3n,39675598211n],1],[263n,[2n,3n,131n,13n,11648737n],3]]){
 const x=(p+m)/4n,n=p*x;
 if(x!==f.reduce((a,b)=>a*b,1n))throw Error('factorization');
 let D=[1n];for(const q of [p,...f])D=D.flatMap(t=>[t,t*q,t*q*q]);
 if(D.filter(t=>t<n&&(t+n)%m===0n).length!==w)throw Error('count');
}
```
