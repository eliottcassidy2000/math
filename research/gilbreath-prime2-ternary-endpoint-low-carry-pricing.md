# A ternary endpoint only buys a second direction past its low carry threshold

The [shared ternary register](https://github.com/eliottcassidy2000/math/blob/b790a118b836b7415db31f19c97447982d9c1dac/research/gilbreath-prime2-global-ternary-register-and-984-late-clusters.md) prices the exceptional row functions, and the [stride-two refinement](https://github.com/eliottcassidy2000/math/blob/e9b72077269fd81d6972a158a510d145484bd1e6/research/gilbreath-prime2-stride-two-endpoint-rank-pricing.md) removes one when the high degree is odd. The low directions carry an independent test: **even high degree need not buy the second direction either**.

Let A_d(u)=[z^d](1+z)^u/(1+z+z²), write d=Pj+r with 0≤r<P, and take P dyadic. On the physical row/column rectangle write u=P h+(v+c), 0≤v<P and 0≤c<P, with the fixed high part of the origin absorbed in h. Set e=[v+c≥P] and ℓ=v+c−Pe. After separating the common two-dimensional remainder, the exceptional columns of this one endpoint are exactly
```
binom(h,j)     · A_r(v+c)
binom(h,j−1)   · [e=1] A_(ℓ−r−2)(ℓ).
```
Here the coefficient at a negative index is zero. Thus the second direction never appears unless **c≥r+3**, and even when it appears it lives only in columns **v≥P+r+2−c**. The first exceptional column is genuinely an uncut polynomial of low Newton degree r. A high-address difference projection does not change these low supports.

## Proof of the low carry formula

Use the [carry cancellation identity](https://github.com/eliottcassidy2000/math/blob/c656547f845c3d4a289b1b3b4849fb519bb5e091/research/gilbreath-prime2-sharp-six-rank-ternary-packet-carry-cancellation.md). With Q=1+z+z² and Λ_d its remainder functional, the carry adds on the row function binom(h,j−1) the low coefficient
```
A_r(ℓ) + Λ_d((1+z)^ℓ z^(Pj)).
```
Since d=Pj+r, subtracting the remainder contribution is exactly taking the coefficient [z^r] of the polynomial quotient of (1+z)^ℓ by Q. To see this, first divide (1+z)^ℓ by Q and then multiply by z^(Pj). The quotient of the lifted remainder has degree <Pj, so cannot contribute to degree d. The reversed denominator is again Q and the reversed numerator is again (1+z)^ℓ. Reversing the polynomial quotient therefore identifies its degree-r coefficient as A_(ℓ−r−2)(ℓ). This is nonzero only if ℓ≥r+2. In the no-carry region there is no second coefficient. In the first coefficient the equality A_r(ℓ)=A_r(v+c) follows from Lucas because the coefficient extraction only uses degree≤r<P; no low cut survives there.

## Consequences for potential terminal routes

For a stride-two ribbon any endpoint with odd j still uses at most one exceptional row function by the previous proof. For even j it can use two only if c≥r+3. Therefore the earlier condition 2E−J≥3933, with E the number of ternary endpoints and J the count with odd high degree, can also deduct every **even** endpoint whose low carry test fails (and still deduplicate the surviving row labels afterwards). This statement applies to each physical stride-two ribbon used in the rank test.

On a family of full-rank stride-two ribbons admitting all P low phases, there is a shared phase for which the additional saving on even endpoints is at least
```
ceil( Σ over even endpoints min(P,r+3)/P ).
```
Indeed each endpoint's c runs over all P values under that common alignment change. The estimate does not assume that independently choosing an alignment for each endpoint is possible. It applies only when all those alignments are certified for the same path interval.

There is also a separate *column* bound, valid on either stride. If the surviving first exceptional columns all have r≤R, and all surviving second columns are supported on v≥V, the free endpoints plus their shared ternary register contribute at most
```
(R+1) + (P−V) + 2
```
rank, regardless of how many distinct high row labels remain. This follows from the low-degree polynomial span and the support dimension of the tail. Combining with the high-label bound is strictly more informative when turns spend their endpoint degrees and their borrow thresholds in a narrow common region. These are arithmetic constraints on possible addresses, not yet an exclusion of the true prime-wall failure geometry.

## Small exact check

```js
const b=(x,k)=>k<0?0:Number((BigInt(x)&BigInt(k))===BigInt(k));
function A(x,k){let z=0;for(let j=0;j<=k;j++)if((k-j)%3!==2)z^=b(x,j);return z;}
for(let l=0;l<70;l++){
 const a=Array.from({length:l+1},(_,j)=>b(l,j));
 const q=Array(l+1).fill(0);
 for(let j=l;j>=2;j--)if(a[j]){
   q[j-2]^=1;a[j]^=1;a[j-1]^=1;a[j-2]^=1;
 }
 for(let r=0;r<=l;r++)if(q[r]!==A(l,l-r-2))throw Error([l,r]);
}
```

The [named prime Pascal lanes](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) distinguish high and low costs; the [guarded Ferrers address](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) identifies the low carry as a physical separator; and the [same-frame Collatz first-hit budget](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf) motivates optimizing the shared phase, not letting each gate choose its own.
