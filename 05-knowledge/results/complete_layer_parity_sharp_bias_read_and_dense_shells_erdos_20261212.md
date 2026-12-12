# Complete-layer parity reads: sharp width recovery and exact dense shells

**Proved, December 12, 2026.** For a complete layered corridor, the exact success counts at fixed activation sizes determine every layer width, up to permutation. More sharply, with n ports and r nonempty layers known, only the first **floor((n−r)/2)** bias coefficients at fair activation are needed. This is the best uniform order for r≥2 and n−r≥2. Separately, the optimal widths at fixed activation are determined below when at most three ports are omitted. These are statements about the complete-layer parity read, not about a general marked pencil or an absolute shtuka.

## Exact inverse, and its sharp stopping point

Let the positive widths be a₁,…,aᵣ with sum n. In the [complete layered path calculation](https://github.com/eliottcassidy2000/math/commit/be827d60deebc8d1e5f03cbb36c09c2f8c5f6879), a selection is visible exactly when every layer receives an odd number of active ports: paths choose one in each layer, and their number is the product of the occupancies, read modulo 2. Let Nₖ be the number of visible k-subsets. Then

```text
Fₐ(x) = ((1+x)^a − (1−x)^a)/2
Σₖ Nₖ x^k = ∏ᵢ Fₐᵢ(x)
V(p) = Σₖ Nₖ p^k (1−p)^(n−k)
G(z) = 2^r V((1−z)/2) = ∏ᵢ (1 − z^aᵢ).
```

The first nonzero Nₖ occurs at k=r, and the sum of the counts is 2^(n−r). Thus even if n and r are omitted from a full count record, they can be recovered. The last identity is an exact coefficient transform, not an assumption of independence within a fixed-size sample.

Put m=n−r and h=floor(m/2). Recover multiplicities in increasing order: after formally dividing out all factors of widths below d, the coefficient of z^d is minus the multiplicity of width d. This needs only coefficients through d. After d=h, the unrecovered widths are all at least h+1. If none or one remains, the total n determines the answer. If k≥2 remain, the total excess above 1 available to all of them is at most m, and the sum above their baseline h+1 is at most m−kh≤m−2h≤1. Thus the remainder consists of copies of h+1, possibly one h+2. This also covers h=0, since then m≤1 and the width profile is unique. No numerical root finding or higher derivatives are required.

For sharpness when h≥1 and r≥2, put ε=m−2h ∈ {0,1} and pad each of the following two pairs with r−2 singletons:

```text
(h, h+ε+2)    and    (h+1, h+ε+1).
```

They have the same n and r and agree through order h−1. Their normalized bias polynomials differ by −z^h(1−z)^(r−1)(1−z^(ε+1)), so the first missing coefficient really is at h. The explicit difference also exhibits near-fair ill-conditioning: an exact inverse does not promise a stable answer from rounded data. For r=1 the profile is known without any coefficients.

## Exact maxima for fixed-size probes near full activation

For exactly n−t active ports, t counts omitted ports. If t>m or m−t is odd, every count is zero. In the remaining cases the maximum over widths is **C(m+1,t)** for t=0,1,2,3, with the following two exceptions (layer order is immaterial):

| Omitted t | Excess m | Layers | True maximum | An optimal profile |
|---:|---:|---:|---:|---|
| 2 | 2 | r≥2 | 4 | 2,2 and singletons |
| 3 | 3 | r=2 | 6 | 2,3 |
| 3 | 3 | r≥3 | 8 | 2,2,2 and singletons |

For the default maximum, put all excess into one layer of width m+1. Some parameter choices have ties.

**Proof.** An initially even layer must lose an odd number of ports, an initially odd layer an even number. Zero omissions therefore require all widths odd. With one omission there is exactly one even width, and its size is the number of choices.

With two omissions, if all widths are odd the count is Σᵢ C(aᵢ,2), largest when all excess is in one layer by convexity. If there are two even widths a,b, the number is ab, bounded by (m+2)²/4 since a+b≤m+2. For m≥4 this is strictly below C(m+1,2). For m=2 both even widths must be 2, giving the stated exception.

With three omissions, either there is one even width a, or there are three. With one even width the count is C(a,3)+aΣ(odd b) C(b,2), so the odd widths can be concentrated into one width B=m+2−a and singletons if r≥2. The loss relative to the default concentrated design is exactly

```text
C(a+B−1,3) − C(a,3) − a C(B,2)
    = (B−1)a(a−3)/2 + C(B−1,3).
```

It is nonnegative for even a≥4, and also for a=2 and odd B≥5 or B=1. The exceptional a=2,B=3 gives 6. With three even widths the count is their product, bounded by ((m+3)/3)^3. For m≥5 this is strictly below C(m+1,3): use m+3≤(8/5)m and m³−m≥(24/25)m³. For m=3 the three widths must all be 2, giving 8. If r=1, all counts are directly binomial.

This is the dense counterpart of [the sparse fixed-size result](https://github.com/eliottcassidy2000/math/commit/25feeee099aa7a0a6a52f9529a151d5a80125a43), not a rule obtained by substituting p=(n−t)/n into a Bernoulli optimum. In fact the exact change in the two-layer activation polynomial when balancing one step, b≥a+2, is
`F_(a+1)F_(b−1) − F_a F_b = x(1−x²)^a F_(b−a−1)`.
Expand F using 1+x and 1−x to obtain it. The signed factor shows why balanced width changes need not improve every fixed-size count.

## Archive transfers

- [March: independence-polynomial interpolation](https://github.com/eliottcassidy2000/math/commit/28e012175934836b3562b6b27db19399fd5ae424). The all-graph model can hit 7 and 21 at x=2 without realizing the same conflict graphs as tournaments. Keep the polynomial and its physical class separate; full recovery here is only for complete layered corridors.
- [August: exchangeable Krawtchouk shell inversion](https://github.com/eliottcassidy2000/math/commit/48be7c804149afd71c28e1853b4beca61d7c81c2). Changing from fixed-cardinality shells to a bias expansion is a signed binomial transform, not IID resampling within each shell. We retain exact integer coefficients and exploit the special product structure for the shortened inverse.
- [November: Moon-chain partition recognition](https://github.com/eliottcassidy2000/math/commit/8cf2b7140ffa0704c4c4d0266a3f39118b94bc71). The scalar Moon product has an exceptional collision; the present factor product is a polynomial instead. Peeling its lowest supported coefficient isolates each width multiplicity without importing scalar prime-factor uniqueness.

## Exact replay

The checked output has 7,337 profiles, 1,200 dense maxima, 231 sharpness pairs, 181,650 literal subsets and 194 exact bias transforms. The proof is independent of these finite ranges.

```js
function choose(n,k){
 if(k<0||k>n)return 0n;
 let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;
}
function* parts(n,r,lo=1){
 if(r===1){if(n>=lo)yield [n];return;}
 for(let a=lo;r*a<=n;a++)for(const x of parts(n-a,r-1,a))yield [a,...x];
}
function fixed(a,t,deleting){
 let z=Array(t+1).fill(0n);z[0]=1n;
 for(const w of a){
  const b=Array(t+1).fill(0n);
  for(let p=deleting?(w+1)%2:1;p<=Math.min(t,w);p+=2)
   for(let j=0;j+p<=t;j++)b[j+p]+=z[j]*choose(w,p);
  z=b;
 }
 return z;
}
function bias(a,h){
 const z=Array(h+1).fill(0n);z[0]=1n;
 for(const w of a)for(let i=h;i>=w;i--)z[i]-=z[i-w];
 return z;
}
function recover(z,n,r){
 const y=z.slice(),a=[];
 for(let d=1;d<y.length;d++){
  const m=Number(-y[d]);if(m<0)throw Error('negative multiplicity');
  for(let k=0;k<m;k++){
   a.push(d);
   for(let j=d;j<y.length;j++)y[j]+=y[j-d];
  }
 }
 const k=r-a.length;if(!k)return a;
 const sum=n-a.reduce((x,y)=>x+y,0),q=Math.floor(sum/k),e=sum%k;
 for(let j=0;j<k;j++)a.push(q+Number(j>=k-e));
 return a;
}
function best(n,r,t){
 const m=n-r;
 if(m<t||(m-t)%2)return 0n;
 if(t===2&&m===2&&r>=2)return 4n;
 if(t===3&&m===3&&r>=2)return r===2?6n:8n;
 return choose(m+1,t);
}
let profiles=0,dense=0,sharp=0,literal=0,transform=0;
for(let n=1;n<=24;n++)for(let r=1;r<=n;r++){
 const m=n-r,h=Math.floor(m/2),mx=Array(4).fill(0n);
 if(r>=2&&h){
  const a=[h,m+2-h,...Array(r-2).fill(1)],b=[h+1,m+1-h,...Array(r-2).fill(1)];
  if(String(bias(a,h-1))!==String(bias(b,h-1))||String(bias(a,h))===String(bias(b,h)))throw Error('sharpness');
  sharp++;
 }
 for(const a of parts(n,r)){
  if(String(recover(bias(a,h),n,r))!==String(a))throw Error('recovery');
  const d=fixed(a,3,true);
  for(let t=0;t<=3;t++)if(d[t]>mx[t])mx[t]=d[t];
  if(n<=11){
   const N=fixed(a,n,false),B=bias(a,n),L=Array(n+1).fill(0n),K=Array(n+1).fill(0n);
   for(let S=0;S<1<<n;S++){
    let off=0,k=0,valid=true;
    for(const w of a){let s=0;for(let i=0;i<w;i++)s+=S>>(off+i)&1;if(!(s&1)){valid=false;break;}off+=w;k+=s;}
    if(valid)L[k]++;
    literal++;
   }
   if(String(L)!==String(N))throw Error('size counts');
   for(let k=0;k<=n;k++)if(N[k])for(let i=0;i<=k;i++)for(let j=0;j<=n-k;j++)K[i+j]+=(i%2?-1n:1n)*N[k]*choose(k,i)*choose(n-k,j);
   if(String(K)!==String(B.map(z=>z*(1n<<BigInt(n-r)))))throw Error('bias transform');
   transform++;
  }
  profiles++;
 }
 if(String(mx)!==String(mx.map((_,t)=>best(n,r,t))))throw Error([n,r,mx]);
 dense+=4;
}
console.log({profiles,dense,sharp,literal,transform});
```
