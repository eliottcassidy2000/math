# Even primitive frequencies of the signed tournament triangle histogram

2026-12-12. This answers the even-frequency direction of [Ramanujan's odd-modular blindness theorem](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_signed_triangle_histogram_odd_modular_blindness_binary_gap_20261212.md). For every primitive root ζ of even order m there is an exact finite exponential formula, componentwise in d mod m. On d≡−1 mod m, the primitive read survives with asymptotic size 2^(d+(d+1)/m). For m=4 it is nonzero for **every d≥1**. The result concerns the signed expected deck, not deterministic decks.

Write G_d for the normalized signed histogram in Ramanujan’s note, b_i=(-1)^(d-i) binom(d,i), and γ(k)=ζ^(−binom(k,2)). Let q=floor((d+1)/m), r=(d+1) mod m. For 1≤a≤m−1 define the short coefficient
```
K_{r,a}(ζ) = Σ_{T subset {0,…,r−1}} (−1)^|T| ζ^(Σ_{j in T} j − binom(a+|T|,2)).
```
Then the exact formula is
```
G_d(ζ) = (−1)^d 2^q Σ_{a=1}^{m−1} K_{r,a}(ζ) (ζ^a−1)^d.
```
In particular, on each progression in d this is an exponential polynomial with bases 2(ζ^a−1)^m per increment of m, permitting cancellations but involving no new coefficient calculation at larger d.

## Proof

Choose η with η²=ζ and primitive order 2m. Because m is even, γ(k+m)=−γ(k). Thus its Fourier expansion on Z/(2m) uses only odd l, say γ(k)=Σ_{l odd} c_l η^(lk). Put u=η^l. Ramanujan’s pinned-position expansion gives
```
G_d(ζ)=2(−1)^(d+1) Σ_{l odd} c_l ∏_{j=0}^d (1−uζ^j)
                                   Σ_{i=0}^d b_i (−uζ^i)/(1−uζ^i).
```
No denominator vanishes, since (uζ^i)^m=−1. Every full group of m product factors contributes 1−u^m=2. Also for any v with v^m=−1,
```
(−v)/(1−v) = 1 − (1+v+⋯+v^(m−1))/2.
```
The constant term disappears under Σ b_i=0 (for d≥1). For each a≥1 the binomial sum Σ b_i ζ^(ai) is (ζ^a−1)^d. Expanding the r leftover product factors and summing c_l u^(a+|T|) gives γ(a+|T|). The overall sign is then (−1)^d, yielding the claimed formula.

## The primitive component cannot follow the odd blindness law

At r=0, K_{0,a}=γ(a), of modulus one. For every primitive even root ζ, the unique a=m/2 has ζ^a=−1; all other magnitudes |ζ^a−1| are at most 2cos(π/m). Therefore along d≡−1 mod m,
```
|G_d(ζ)/2^(d+q) − γ(m/2)| ≤ (m−2) cos(π/m)^d.
```
For m=2 there are no other terms. For m≥4 this gives a completely explicit eventual nonvanishing threshold on the progression. In contrast, odd-order frequencies vanish identically above Ramanujan's bound. Thus parity is not the only indefinitely visible read: every even modulus retains a genuinely primitive frequency infinitely often.

For m=4, ζ=i, and a=m/2, direct evaluation gives K_{r,2}/γ(2) equal to 1, 2, 3+i, 2+2i for r=0,1,2,3. Each has magnitude at least one. Every other K has absolute value at most 2^r≤8, so the difference from the normalized leading term is at most 16·2^(−d/2), strictly less than one for d≥9. The exact Gaussian-integer checks below cover d=1 through 8 separately. The general nonvanishing on all progression residues for every even modulus is not asserted.

## Exact replay

Compare the formula against a literal sign-word histogram at primitive roots of the stated orders in the finite field of 1,201 elements; the short Gaussian-integer checks use the actual fourth root and exact BigInts. The complex theorem itself follows from the identities above.
```js
function bin(d,k){let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(d+1-j)/BigInt(j);return x;}
function h(d){
 const B=Array.from({length:d+1},(_,i)=>bin(d,i)*((d-i)%2?-1n:1n));
 const V=Array(1+Math.floor((d+1)**2/4)).fill(0n);
 for(let m=0;m<2**(d+1);m++){
  let inv=0,minus=0,w=0n;
  for(let i=0;i<=d;i++)if(m>>i&1){minus++;w-=B[i];}else{inv+=minus;w+=B[i];}
  V[inv]+=minus%2?-w:w;
 }
 return V;
}

const p=1201,f=x=>(x%p+p)%p;
function pow(a,n){let b=1;a=f(a);for(;n;n>>=1,a=f(a*a))if(n&1)b=f(a*b);return b;}
function chooseRoot(m){for(let z=2;z<p;z++)if(pow(z,m)===1&&Array.from({length:m-1},(_,i)=>i+1).every(i=>pow(z,i)!==1))return z;throw Error(m);}
function formula(d,m,z){const q=Math.floor((d+1)/m),r=(d+1)%m;let total=0;
for(let a=1;a<m;a++){
 let K=0;for(let T=0;T<1<<r;T++){let k=0,s=0;for(let j=0;j<r;j++)if(T>>j&1){k++;s+=j;}
  const e=((s-(a+k)*(a+k-1)/2)%m+m)%m;K=f(K+(k%2?-1:1)*pow(z,e));
 }
 total=f(total+K*pow(pow(z,a)-1,d));
}
return f((d%2?-1:1)*pow(2,q)*total);}
let tests=0;
for(let d=1;d<=14;d++){
 const H=h(d);
 for(const m of [2,4,6,8,10,12]){
  const z=chooseRoot(m);let t=0;H.forEach((x,i)=>t=f(t+Number(x%BigInt(p))*pow(z,i%m)));
  if(t!==formula(d,m,z))throw Error([m,d,t,formula(d,m,z)]);tests++;
 }
 if(d<=8){let a=0n,b=0n;H.forEach((x,i)=>{if(i%2===0)a+=(i%4===0?x:-x);else b+=(i%4===1?x:-x);});if(a===0n&&b===0n)throw Error("mod four");}
}
console.log({tests});
```
