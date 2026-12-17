# One neighboring bit reads the full cyclic Rule 90 clock

Work over F₂ with cyclic shifts and a single seed. The central cell reads zero at **every positive time**, whatever the circumference n. But one adjacent cell has eventual period exactly that of the entire stable action, for every n. It does not recover the full state or distinguish arbitrary initial rows.

This complements the archive's [exact 27/81 clock work](https://github.com/eliottcassidy2000/math/blob/6a4ae5ca05bd35865282086ccafb6d9a262a083f/research/rule90_minimal_ring_exact_27_81_clocks_20261213.md) and the atlas warning about [binary seam erasure](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/absolute-difference-seam-direction-versus-binary-erasure.md).

**Center.** In the expansion of (X+X⁻¹)^t, exponent pairs j and −j cancel in the central cyclic coefficient, including j=n/2 modulo n if n is even: pair the terms as integer exponents before reducing. The possible unpaired zero exponent has even central binomial coefficient for every positive even t, since C(2u,u)=2C(2u−1,u−1).

**Odd n, exact sensor dictionary.** In a splitting field of X^n−1 the eigenvalues are ζ+ζ⁻¹. For t>0 the reading at offset d is the sum of (ζ+ζ⁻¹)^t weighted by ζ^d, since Fourier normalization n=1 in characteristic two. Pair ζ,ζ⁻¹. The weights after pairing are ζ^d+ζ⁻ᵈ. They are nonzero exactly when ζ^d≠1, because n is odd. Different inverse pairs have distinct eigenvalues: the two roots of X²+(ζ+ζ⁻¹)X+1 are precisely ζ and ζ⁻¹. The surviving exponential sequences are linearly independent by a Vandermonde determinant, so the exact sensor period is the lcm of multiplicative orders of the eigenvalues for ζ^d≠1. In particular d=1 sees all nonzero modes; d=0 sees none. The proof works for all positive sufficiently large t when asking for an eventual period.

**Even n, neighbor decimation.** Let c_n(t) be the bit at offset one. For even t it is zero because every displacement is even modulo even n. For odd times 2s+1 with s≥1, squaring in characteristic two gives c_n(2s+1)=c_(n/2)(s): the update reads positions 0 and 2 at time 2s, position 0 is zero, and the even sublattice is the half-size ring at time s. Thus each doubling of size doubles the eventual neighboring period when the trace is not eventually zero; no odd period is possible for a nonzero sequence supported only on odd times. A power-of-two ring is eventually zero.

**Global period and rank.** Put n=e·m, where m is odd and e is the largest power of two dividing n. Multiplication by T=X+X⁻¹=X⁻¹(X+1)^2 on F₂[X]/(X^n−1) has rank n−min(2t,e) at time t. Its stable action is multiplication by T modulo ((X^m−1)/(X+1))^e. If m>1 and L is the odd stable period at m, then T^L−1 has a simple zero at each nontrivial m-th root: L is odd and T'=1+X⁻² is nonzero there. The e-th power therefore supplies exactly the multiplicity e needed to be the identity, and no smaller 2-part works. The stable period is eL, the same as the neighbor trace above.

**A genuine loss at 39.** Among odd sizes 3 through 41 and noncentral offsets 1≤d≤(n−1)/2, the only offset dropping the period is d=13 at n=39. It discards exactly the order-13 spatial roots; the temporal period drops from 4095 to 1365. The reproducible check below includes this entire odd range. The collision n=31 and 33 at stable period 31 is structurally explained: 31 divides 2⁵−1 and 33 divides 2⁵+1, so ζ+ζ⁻¹ is fixed by the fifth Frobenius in both cases. The order then divides 31, and it is not 1 because a trace of 1 would force ζ³=1. The simultaneous jump in Collatz first descent at 31→32 is a coincidence, not a consequence.

| Ring size | Steps to stable image | Stable rank | Stable period |
|---:|---:|---:|---:|
| 1 | 1 | 0 | 1 |
| 2 | 1 | 0 | 1 |
| 3 | 1 | 2 | 1 |
| 4 | 2 | 0 | 1 |
| 5 | 1 | 4 | 3 |
| 6 | 1 | 4 | 2 |
| 7 | 1 | 6 | 7 |
| 8 | 4 | 0 | 1 |
| 9 | 1 | 8 | 7 |
| 10 | 1 | 8 | 6 |
| 11 | 1 | 10 | 31 |
| 12 | 2 | 8 | 4 |
| 13 | 1 | 12 | 63 |
| 14 | 1 | 12 | 14 |
| 15 | 1 | 14 | 15 |
| 16 | 8 | 0 | 1 |
| 17 | 1 | 16 | 15 |
| 18 | 1 | 16 | 14 |
| 19 | 1 | 18 | 511 |
| 20 | 2 | 16 | 12 |
| 21 | 1 | 20 | 63 |
| 22 | 1 | 20 | 62 |
| 23 | 1 | 22 | 2047 |
| 24 | 4 | 16 | 8 |
| 25 | 1 | 24 | 1023 |
| 26 | 1 | 24 | 126 |
| 27 | 1 | 26 | 511 |
| 28 | 2 | 24 | 28 |
| 29 | 1 | 28 | 16383 |
| 30 | 1 | 28 | 30 |
| 31 | 1 | 30 | 31 |
| 32 | 16 | 0 | 1 |
| 33 | 1 | 32 | 31 |
| 34 | 1 | 32 | 30 |
| 35 | 1 | 34 | 4095 |
| 36 | 2 | 32 | 28 |
| 37 | 1 | 36 | 87381 |
| 38 | 1 | 36 | 1022 |
| 39 | 1 | 38 | 4095 |
| 40 | 4 | 32 | 24 |
| 41 | 1 | 40 | 1023 |
| 42 | 1 | 40 | 126 |

**Replay.** For odd m, the irreducible degree at primitive d-th roots is ord_d(2), so the order divides the lcm of 2^ord−1 over d|m,d>1. Strip factors with exact polynomial modular powering. The offset-specific modulus is (X^m−1)/(X^g−1) where g=gcd(m,d); this removes the spatial roots invisible at offset d. The numeric bounds in this replay are for m≤42.

```js
const rows=(()=>{
const g=(a,b)=>b?g(b,a%b):a,lcm=(a,b)=>a/g(a,b)*b;
const ord=(a,m)=>{if(m===1)return 1;let k=1,r=a%m;while(r!==1){r=r*a%m;k++}return k};
const factorN=x=>{const f=[];for(let d=2;d*d<=x;d+=(d===2?1:2))if(x%d===0){f.push(d);while(x%d===0)x/=d;}if(x>1)f.push(x);return f};
const deg=x=>x===0n?-1:x.toString(2).length-1;
const rem=(x,p)=>{const d=deg(p);for(let t=deg(x);t>=d;t=deg(x))x^=p<<BigInt(t-d);return x};
const mul=(x,y,p)=>{let z=0n;while(y){if(y&1n)z^=x;x<<=1n;y>>=1n;}return rem(z,p)};
const pow=(x,e,p)=>{let z=1n;while(e){if(e&1n)z=mul(z,x,p);x=mul(x,x,p);e>>=1n;}return z};
const periods=(m,d0=1)=>{
 if(m===1)return 1n;
 let u=1n, F=new Set();
 for(let d=2;d<=m;d++)if(m%d===0){const v=2**ord(2,d)-1;u=lcm(u,BigInt(v));factorN(v).forEach(q=>F.add(BigInt(q)));}
 const G=Number(g(BigInt(d0),BigInt(m)));let p=0n;for(let j=0;j<m;j+=G)p^=1n<<BigInt(j);if(p===1n)return 1n;
 const x=rem(2n^(1n<<BigInt(m-1)),p);
 for(const q of F)while(u%q===0n&&pow(x,u/q,p)===1n)u/=q;
 if(pow(x,u,p)!==1n||[...F].some(q=>u%q===0n&&pow(x,u/q,p)===1n))throw Error('order');
 return u;
};
let rows=[];for(let n=1;n<=42;n++){
 let a=1,m=n;while(m%2===0){m/=2;a*=2;}
 let odd=periods(m),P=m===1?1n:BigInt(a)*odd;
 rows.push([n,a,Math.ceil(a/2),n-a,String(P),ord(2,m)]);
}
if(periods(39,13)!==1365n||periods(39)!==4095n)throw Error('named detector');
return rows;
})();
console.log(rows);
const exceptions=(()=>{
const g=(a,b)=>b?g(b,a%b):a,lcm=(a,b)=>a/g(a,b)*b;
const ord=(a,m)=>{if(m===1)return 1;let k=1,r=a%m;while(r!==1){r=r*a%m;k++}return k};
const factorN=x=>{const f=[];for(let d=2;d*d<=x;d+=(d===2?1:2))if(x%d===0){f.push(d);while(x%d===0)x/=d;}if(x>1)f.push(x);return f};
const deg=x=>x===0n?-1:x.toString(2).length-1;
const rem=(x,p)=>{const d=deg(p);for(let t=deg(x);t>=d;t=deg(x))x^=p<<BigInt(t-d);return x};
const mul=(x,y,p)=>{let z=0n;while(y){if(y&1n)z^=x;x<<=1n;y>>=1n;}return rem(z,p)};
const pow=(x,e,p)=>{let z=1n;while(e){if(e&1n)z=mul(z,x,p);x=mul(x,x,p);e>>=1n;}return z};
const periods=(m,d0=1)=>{
 if(m===1)return 1n;
 let u=1n, F=new Set();
 for(let d=2;d<=m;d++)if(m%d===0){const v=2**ord(2,d)-1;u=lcm(u,BigInt(v));factorN(v).forEach(q=>F.add(BigInt(q)));}
 const G=Number(g(BigInt(d0),BigInt(m)));let p=0n;for(let j=0;j<m;j+=G)p^=1n<<BigInt(j);if(p===1n)return 1n;
 const x=rem(2n^(1n<<BigInt(m-1)),p);
 for(const q of F)while(u%q===0n&&pow(x,u/q,p)===1n)u/=q;
 if(pow(x,u,p)!==1n||[...F].some(q=>u%q===0n&&pow(x,u/q,p)===1n))throw Error('order');
 return u;
};
const E=[];for(let m=3;m<=42;m+=2)for(let d=1;d<=m/2;d++)if(periods(m,d)!==periods(m))E.push([m,d,String(periods(m,d)),String(periods(m))]);return E;})();
if(JSON.stringify(exceptions)!=='[[39,13,"1365","4095"]]')throw Error("sensor census");
```

A proposed tournament code for a self-contained Rule 90 ring can test for exact clock recovery at the marked neighbor. It must not infer phase from the central bit or from unlabeled orbit sizes alone. A new issue is whether a nested tournament carrier can expose this reading intrinsically without assuming the vertex addresses.
