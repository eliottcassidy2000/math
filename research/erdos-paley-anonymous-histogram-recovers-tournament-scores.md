# The anonymous Paley shift histogram recovers the induced scores

Let T be any tournament with an orientation-reversing automorphism f, and let A be an f-invariant nonempty vertex set of size a. For any vertex z let N(z) count the outneighbors of z in A (one may use inneighbors instead). Write H_j = # {z : N(z)=j}, without retaining *any* vertex names. Then the multiplicities I_j of induced outdegrees in T[A] are recovered exactly by
```
I_j = sum from r=0 to j of (H_r − H_(a−r)),      0≤j≤a−1.
```
It follows that the same unlabeled data also separate the outside degree histogram, as H_j−I_j, with I_a=0. No regularity hypothesis on T is needed.

In the Paley tournament over a prime field p≡3 mod4, the map z↦c−z reverses arrows. Hence this applies to the [two-nonsquare Gilbreath ramp support](https://github.com/eliottcassidy2000/math/blob/e1caa1bf03892712c9d63d01cd43794c12156d7e/research/shannon-gilbreath-paley-ramp-third-moment-reads-directed-triangles.md) with c=10. It extends the directed-triangle read to the entire score multiset and complements the [named-count support inverse](https://github.com/eliottcassidy2000/math/blob/be1fad0f5dac29665038c30e1d34dc2c0d3e2089/research/riemann-gilbreath-paley-shift-count-inverts-marked-ramp-support.md); it does not recover the labeled support.

## Proof

Arrow reversal gives N(z)+N(f(z))=a−1_A(z), even if f is not an involution. Thus outside A the histogram O_j has O_j=O_(a−j), while inside A one has I_j=I_(a−1−j). Subtract the reflected full histograms: H_j−H_(a−j)=I_j−I_(j−1). Summing from the lower boundary I_(−1)=0 gives the formula.

## The finite odd-moment version

Write w=2d−(a−1) for the centered induced score and M_k=sum over all z of (2N(z)−a)^k. For r≥0,
```
M_(2r+1) = − sum from j=0 to r of binom(2r+1,2j) * sum over A of w^(2j).
```
Outside terms cancel; inside, pair w with −w and expand (w−1)^(2r+1). Hence the odd moments 1,3,...,2m−1 with m=ceil(a/2) also determine the score multiset. They give its first m even centered moments by triangular substitution (diagonal −(2r+1)); there are only m possible squared score values, so the Vandermonde system is invertible. When a is given, M_1=−a is redundant.

The fifth moment can distinguish profiles the cubic cannot. In the nonsquare-arrow Paley tournament mod 19, the symmetric supports {±2,±3,±5} and {±2,±4,±5} have induced scores (1,1,1,4,4,4) and (0,2,2,3,3,5). Both have three-moment −168 (two directed triangles), but fifth moments −2976 and −6816. These are exact integer reads.

```js
const p=19,mod=x=>(x%p+p)%p;
const sq=new Set(Array.from({length:p},(_,i)=>i*i%p));
for(const [middle, wanted, fifth] of [[3,"1,1,1,4,4,4",-2976],[4,"0,2,2,3,3,5",-6816]]){
 const A=[2,-2,middle,-middle,5,-5].map(mod),a=A.length;
 const N=Array.from({length:p},(_,z)=>A.filter(x=>!sq.has(mod(x-z))).length);
 const H=Array(a+1).fill(0);for(const n of N)H[n]++;
 const decoded=[];let s=0;
 for(let j=0;j<a;j++){s+=H[j]-H[a-j];for(let k=0;k<s;k++)decoded.push(j);}
 const moment=k=>N.reduce((v,n)=>v+(2*n-a)**k,0);
 if(decoded.join()!==wanted||moment(3)!==-168||moment(5)!==fifth)throw Error("check");
}
```

The mechanism is the one-step mismatch between the outside reflection center and the inside reflection center: the vertex at the mark has no self-arc. An aggregate count thus exposes a precise tournament invariant, without counting named lags, inferring a rational rank, or making any claim about prime starts.
