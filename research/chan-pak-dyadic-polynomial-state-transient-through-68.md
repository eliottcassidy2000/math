# Exact polynomial-state dyadic entry through 68 bits

The [linear dyadic entry bound](https://github.com/eliottcassidy2000/math/blob/a07119824236cf43f6d8c05876454fbe1a311c2d/research/euler-chan-pak-dyadic-clock-linear-entry.md) gives s wrappers modulo 2^s, and the [unrestricted-vector counterexample](https://github.com/eliottcassidy2000/math/blob/36ab88f9d1edf0aedc2096693d42c2e38b88417d/research/euler-chan-pak-full-vector-stable-entry-caveat.md) shows Gauss's original half-bound argument does not work for arbitrary vectors. For the actual integral odd-polynomial states, an exact exhaustive replay gives the following stronger **finite** result: at every precision 1≤s≤68 the worst entry time is already attained by the singleton polynomial f(x)=x and equals
```
N_s = min{n≥0 : 2n+1+[n≡1 (mod 3)] ≥ s}.
```
In particular every tested precision enters within ceil(s/2), and the extra bit every third step is a precise candidate for a future contraction theorem, not an all-precision claim.

## Replace a 2^s vector by a linear-size test

Let Bf(k)=k²f(k)+k(f(k+1)−f(k−1)). On the full residue ring of argument functions, B is idempotent modulo two. Hence B^s(B−I)^s=0 mod 2^s. This is also valid on the invariant module of integral odd-polynomial evaluations. The two coprime factors decompose it into a stable invertible summand and a part killed by B^s. The polynomial (B−I)^s kills the stable summand and is invertible on the nilpotent summand. Therefore the exact entry time of a given polynomial f is the least n with B^n(B−I)^s f vanishing as a function.

The integral odd polynomials have monic triangular basis
```
x · ∏_{j=1}^m (x²−j²),   m≥0 .
```
At integers these equal products of 2m+1 consecutive integers and are divisible by (2m+1)!. Consequently all basis members from the first odd d₀ with v₂(d₀!)≥s onward already vanish; only odd monomials through degree d₀−2 need be tested. After s+n operator steps a test polynomial has degree at most d₀−2+2(s+n). A polynomial of degree D that vanishes on D+1 consecutive integers modulo 2^s vanishes on all integers, by its Newton finite-difference expansion; no factorial division modulo 2^s is required. The replay computes more than this many consecutive samples at each stage, with one extra argument read per operator application. Thus the finite check covers *every integral odd polynomial*, not just the starting monomials of low degree.

Exact integer replay:
```js
function run(s){
 const M=(1n<<BigInt(s))-1n;let d=1;for(let m=1;;m+=2){let z=m,v=0;while(z){z>>=1;v+=z}if(v>=s){d=m-2;break}}
 const L=d+6*s+5,xb=Array.from({length:L},(_,k)=>BigInt(k)),sq=xb.map(k=>k*k);
 const result=[];
 for(let p=1;p<=d;p+=2){
  let a=xb.map(x=>x**BigInt(p)&M),b=new Array(L);
  const step=c=>{const len=a.length-1;let v=0n;b[0]=(-c*a[0])&M;v|=b[0];for(let k=1;k<len;k++){const z=((sq[k]-c)*a[k]+xb[k]*(a[k+1]-a[k-1]))&M;b[k]=z;v|=z}b.length=len;[a,b]=[b,a];return v;};
  let v;for(let j=0;j<s;j++)v=step(1n);let n=0;while(v&&n<s){n++;v=step(0n);}if(v)throw Error('entry');
  result.push([p,n]);
 }
 return result;
}
for(let s=1;s<=68;s++){
 const a=run(s); let n=0;
 while(2*n+1+Number(n%3===1)<s)n++;
 if(Math.max(0,...a.map(w=>w[1]))!==n||(a[0]?.[1]??0)!==n)throw Error("entry at "+s);
}
```

The observed contraction budget is equivalent at these precisions to common nilpotent divisibility covering 2n+1 bits plus one more when n≡1 mod3, with f=x giving sharpness. The argument rechecks divisor precision in the polynomial evaluation module, so it is unaffected by the arbitrary-vector obstruction.
