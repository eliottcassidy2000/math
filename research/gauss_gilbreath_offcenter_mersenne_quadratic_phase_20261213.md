# The off-center deficit has an exact Mersenne phase

[Hardy's first off-center band](https://github.com/eliottcassidy2000/math/commit/60f921af0bbaf02ceac70b5a8db607f689bf46a7) and [Euclid's Mersenne formulation](https://github.com/eliottcassidy2000/abstract-structures/commit/c353bef75b275f91ace4b7299beb3ec61b2183d2) give two mirror words for each partition of the half-deficit s, in the band 0≤s<H. Put k=t−2, W=2^k−1 and B=2^(k−1). Before the factor of two, this is the coefficient a_k(s) of
```
1 / [(1−z^W) D_k(z)],    D_k(z)=product_{i=0}^{k−1}(1−z^(2^i)).
```
The exact minimal quasiperiod is BW. Moreover, there is an exact splitting into a degree-k dyadic quasipolynomial of period B and a mean-zero, purely periodic residue term E_k of period W. For k≥2, its least period really is W, and it satisfies
```
E_k(2s)=E_k(s),           E_k(−s)=(−1)^k E_k(s).
```
At five folds (k=3, W=7), the entire odd-period component is **χ_7(s)/7**, with χ_7 the quadratic character modulo seven. For the physical count of mirror words double it. H enters only as the validity bound for the integer half-deficit; this is not a theorem saying such words occur on prime diagonals.

## Proof by the two coprime pole sets

At each nontrivial W-th root ζ the pole is simple and its contribution is ζ^(−s)/(W D_k(ζ)); sum these contributions to obtain E_k(s). All remaining poles are B-th roots, with the pole at one of order k+1. Partial fractions give the dyadic quasipolynomial, with leading term s^k/(k! W product_i 2^i). Both components hold for all nonnegative s, since the rational generating function is proper. A quasipolynomial of period Q has generating-function poles only at Q-th roots, by summing polynomials on residue classes. Nonzero poles at primitive B-th and W-th roots (when B or W is one read the corresponding requirement as trivial) force Q to be a multiple of both. Similarly the nonzero Fourier coefficient at each primitive W-th root forces exact least period W for the odd component.

At a W-th root, multiplication of the exponent set {1,2,…,2^(k−1)} by 2 cyclically permutes it, since 2^k≡1 mod W. Inverting ζ multiplies the denominator D_k(ζ) by (−1)^k: the total exponent is 1+2+⋯+2^(k−1)=W. Reindexing the Fourier sum gives the two claimed symmetries.

At W=7 write ζ=e^(2πi/7), τ=Σ_{a=1}^6 χ_7(a)ζ^a. Expanding D_3(ζ)=(1−ζ)(1−ζ²)(1−ζ⁴) yields −(ζ+ζ²+ζ⁴)+(ζ³+ζ⁵+ζ⁶)=−τ. The conjugate at ζ^a is −χ_7(a)τ by a change of variable. Hence the Fourier sum for E_3 equals −[Σ χ_7(a)ζ^(−as)]/(7τ)=χ_7(s)/7, including value zero at multiples of seven. This computes the character directly from the fold partition, without any assumption about primes.

## Replay

A forward difference with step B of order k+1 kills the dyadic component and is invertible on the nonconstant W-Fourier modes, since B and W are coprime. The following checks the resulting least period for seven clock sizes and the quadratic-character formula in the five-fold case.

```js
function gcd(a,b){return b?gcd(b,a%b):a}
function d(f,s,B,k){let a=Array.from({length:k+1},(_,j)=>f[s+j*B]);while(a.length>1)a=a.slice(1).map((x,j)=>x-a[j]);return a[0]}
for(let k=1;k<=7;k++){
 const W=2**k-1, B=2**(k-1), L=3*W+(k+1)*B, f=Array(L+1).fill(0n);f[0]=1n;
 for(let c of [...Array.from({length:k},(_,i)=>2**i),W])for(let i=c;i<=L;i++)f[i]+=f[i-c];
 const a=Array.from({length:3*W},(_,s)=>d(f,s,B,k+1));
 for(let s=0;s<2*W;s++)if(a[s]!==a[s+W])throw Error([k,s,"period"]);
 for(let p=1;p<W;p++)if(W%p===0&&a.slice(0,W).every((x,i)=>x===a[(i+p)%W]))throw Error([k,p,"minimal"]);
 if(k===3){let g=Array.from({length:L+1},(_,s)=>[0n,1n,1n,-1n,1n,-1n,-1n][s%7]);
  for(let i=0;i<3*W;i++)if(7n*a[i]!==d(g,i,B,k+1))throw Error("quadratic");}
}
console.log("seven clock sizes");
```
