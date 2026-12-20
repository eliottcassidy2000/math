# An all-tick fixed-weight formula for the marked-gap holding clock

[Cauchy's parity product](https://github.com/eliottcassidy2000/math/blob/6be05b60d3cbf58fa92165428d620163ded94f7b/research/cauchy-gilbreath-marked-gap-exact-dyadic-holding-clock.md#sampling-the-initial-interior) samples the first hold at dyadic times. This extends it to **every tick** and computes the non-dyadic count by a polynomial-size Pascal recursion rather than enumerating all masks or all Fourier characters.

Keep two marked 1s at distance d and let A(X) be the d-bit interval from the left mark inclusive to the right mark exclusive. Fix the weight w among its d−1 unconstrained sites and keep fair inverse coins. Put s=2^v₂(d), r=min(t,s), and let m be the least power of two ≥max(1,r), so m divides d; set ℓ=d/m. The conditional probability of holding for at least t unchanged ticks equals
```
2^(r−t) / binom(d−1,w) · # {interiors of weight w with (1+X)^r | A}.
```
This is Cauchy's ring formula, averaged over a uniform fixed-weight interior.

For b∈{0,1}, let W_(m,r)^(b)[j] count words of weight j and first bit b in the binary linear code
```
c_i = Σ_(0≤h<r) u_h binom(i,h) mod 2,   0≤i<m.
```
Lucas makes the code periodic mod m when evaluated on d sites. Walsh filtering the r divisibility equations gives the exact integer count
```
2^(−r) Σ_(b,j) (−1)^b W_(m,r)^(b)[j]
   [z^w] (1−z)^(ℓj−b) (1+z)^(d−1−ℓj+b).
```
Terms with zero count are omitted. For an independent Bernoulli(p) **initial** interior, replace the coefficient by (1−2p)^(ℓj−b) and omit the binomial normalization. The first mark is the reason for the (−1)^b factor and subtracting b from the negative-weight positions. This computation does not posit independence between later holding clocks.

## One triangular recursion, not a character enumeration

For m=1 the codes are {0} and {0,1} according as r=0 or 1. For m=2h and r≤h, every word is a repeated pair (x,x), so double the weight and keep the first bit. For r>h, write the word as (x,x⊕y), with x unrestricted of length h and y in the shorter code of parameter r−h. This is just Lucas on the new high address bit. For a word y of weight j with y₀=e and for fixed x₀=b, its contribution to the ordinary weight polynomial is
```
z^(e ? 1 : 2b) · (2z)^(j−e) · (1+z²)^(h−1−j+e).
```
Indeed a one of y contributes one one under either choice of x, and a zero contributes either none or two. Multiply by its shorter-code count and sum. This recursion halves m at each step and uses only the degree-m weight lists. It also recovers Cauchy's disjoint parity-class formula when r is a power of two. At a genuinely nondyadic example d=12,t=3, the eligible counts at weights 1,3,5,7,9,11 are 2,45,108,90,10,1 respectively (even weights fail).

## Exact replay

The following independently compares the formula with the bitwise divisibility stencil for all 346 time/weight combinations through d=14. The arithmetic is integer throughout.

```javascript
const C=(n,k)=>{if(k<0||k>n)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;};
function spectra(m,k){
 if(m===1)return [[1n,0n],[0n,k===1?1n:0n]];
 const h=m/2,ans=Array.from({length:2},()=>Array(m+1).fill(0n));
 if(k<=h){const W=spectra(h,k);for(let b=0;b<2;b++)for(let j=0;j<=h;j++)ans[b][2*j]=W[b][j];return ans;}
 const V=spectra(h,k-h);
 for(let b=0;b<2;b++)for(let e=0;e<2;e++)for(let j=e;j<=h-1+e;j++){
  const ones=j-e,z=h-1-ones;if(!V[e][j])continue;
  for(let a=0;a<=z;a++)ans[b][ones+(e?1:2*b)+2*a]+=V[e][j]*(1n<<BigInt(ones))*C(z,a);
 }
 return ans;
}
function count(d,k,w){
 let m=1;while(m<k)m*=2;const l=d/m,W=spectra(m,k);let t=0n;
 for(let b=0;b<2;b++)for(let j=b;j<=m;j++)if(W[b][j]){
  const h=l*j-b;let poly=0n;for(let i=0;i<=w;i++)poly+=(i%2?-1n:1n)*C(h,i)*C(d-1-h,w-i);
  t+=(b?-1n:1n)*W[b][j]*poly;
 }
 if(t%(1n<<BigInt(k)))throw Error("integrality");
 return t>>BigInt(k);
}
let checked=0;for(let d=1;d<=14;d++)for(let k=0;k<=(d&-d);k++){
 const arr=Array(d).fill(0n);for(let x=1;x<(1<<d);x+=2){let syndrome=0,w=-1;for(let i=0;i<d;i++)if((x>>>i)&1){w++;for(let j=0;j<k;j++)if((i&j)===j)syndrome^=1<<j;}if(!syndrome)arr[w]++;}
 for(let w=0;w<d;w++){if(count(d,k,w)!==arr[w])throw Error([d,k,w]);checked++;}
}
if(checked!==346)throw Error("missing checks");
```

The transfer from the [fixed-weight Rule 172 chamber count](https://github.com/eliottcassidy2000/math/blob/ff86005e013f60109f709895e40b7d6effdcabba/research/heraclitus-rule172-exact-finite-weight-tie-generating-function.md) is the retained weight, not the dynamics. The Rule 90 holding model here is synthetic and does not assign a law to prime gaps.
