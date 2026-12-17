# A dyadic jet cut for the prime-2 Hall ribbon

The [Boolean-submask Hall graph](https://github.com/eliottcassidy2000/math/blob/e907dbabb81dde8ded169a42498cc6ab67d349ca/research/gilbreath-prime2-hall-boolean-submask-endpoint-support.md) keeps the low addresses of each endpoint after an invertible ternary filter. Its matching bound can still overcount severely: the two sides of a wrap may belong to the **same** high function, so one must add the two low vectors, not read their supports independently. A common change of low basis gives a second, complementary Hall test.

## Reassemble before projecting

Work in R = F₂[z]/(z^P−1) for a dyadic ribbon width P. For an endpoint with low origin c and low degree r, let L and W be its nonwrapped and wrapped Boolean masks. Thus

    L = sum_{k submask c, k≤r} z^(r−k),
    W = sum_{k submask c, k>r} z^(P+r−k).

By the pinned filter proof, the actual two low vectors differ from L and W only in the last two physical slots. Denote their named high factors, after the high projection, by A and B. Use zero for a factor killed by that projection. Modulo the common two-dimensional low boundary space, the contribution is

    A ⊗ L + B ⊗ W
      = A ⊗ F + (A+B) ⊗ W
      = B ⊗ F + (A+B) ⊗ L,
    F = z^(r−c)(1+z)^c in R.

Indeed, replacing a submask k of c by c−k complements its selected bits without a borrow, and Lucas gives the resulting coefficient expansion of (1+z)^c. The power z^(r−c) is a unit even if negative. Under the invertible low substitution t=1+z, the ring is F₂[t]/t^P; the first nonzero coefficient of F is exactly at degree c. Thus F has **zero** low jets below c, even if its physical support consists of all P columns.

When j=floor(D/P) is odd and the high origin is odd, the [stride-two formula](https://github.com/eliottcassidy2000/math/blob/e9b72077269fd81d6972a158a510d145484bd1e6/research/gilbreath-prime2-stride-two-endpoint-rank-pricing.md) gives A=B, so the second summand disappears. When the high origin is even or the two high labels differ, this disappearance is not valid. Keeping the difference A+B as the named high factor prevents a false cancellation.

## The cut

Choose a low cutoff a in [0,P] and, optionally, remove the first b coordinates of a common high Newton basis on the physical ribbon. Removing these high coordinates costs at most b rank. Discarding low jets of degree a or higher costs at most P−a rank. In the retained rectangle:

1. Drop every full term with c≥a.
2. For every other full term choose A or B as above and use its actual surviving coefficients. For every split term keep the corresponding W or L with factor A+B. Terms with zero factors vanish.
3. If the same high vector is used repeatedly, XOR its low vectors before counting marks. Identical low vectors or further linear dependencies can also be removed by ordinary binary elimination.

If M(a,b) is the matching number of the resulting support graph between the distinct surviving high vectors and the low jets, the original free-cluster rank is at most

    4 + b + (P−a) + M(a,b).

The four dimensions are the two physical boundary columns before the substitution (their images need not be the last two jets), and the shared ternary remainder of rank at most two. To prove the remaining bound, write the retained exceptional matrix as HW, with one column of H per distinct high vector and the associated XOR-aggregated row in W. Every nonzero minor of W has a nonzero determinant term, hence an equal-size matching. One may use the actual rank of HW instead of M. The high Newton projection is exact: in the coordinate q the coefficient of binom(q,i) in binom(q+s,k) is binom(s,k−i), including negative integral shifts s; truncate at the number of available high samples. This rule also applies to sums such as A+B.

In the existing anchored range the required free-cluster rank is 3,935. Consequently every such cut, for any choices of decompositions, must obey b+(P−a)+M(a,b)≥3,931. This may be imposed alongside the 3,933 exact-boundary physical matching test; the two bounds need not dominate each other on every input. A simpler bound without any low support graph replaces M with the dimension of the span of retained high factors.

## Strict separation in the endpoint model

Take P=8192 and 3,933 model endpoints with c=P−1, distinct r=0,…,3932, and distinct high Newton degrees k=0,…,3932, with A=B=binom(q,k). These high factors have the required odd-degree/odd-origin local form: take post-projection shift 0 and pre-projection lower index k+2048 in the stride-two formula. The filtered physical graph is complete on the 8,190 interior low columns, even retaining exact boundary columns, so it admits a matching of size 3,933. Nevertheless F is the same all-ones vector for every endpoint: in low jets it is t^(P−1). The (a,b)=(P−1,0) cut has M=0. The entire exceptional matrix has rank at most three, or at most five with the common ternary remainder. No claim is made that these independent endpoints occur together on a valid larger-parent route. This is a separation of the two rank tests, not a new prime bound. For real routes the remaining target is controlling the split factors and the mass of small-c full terms; no halting or convergence claim comes from recursive choice of the cuts.

The exact contraction is the same shared-index discipline as the [integer tensor endpoint model](https://github.com/eliottcassidy2000/math/blob/3ae6f4a8303777d90882337a54754ae3a591cfdc/research/lonely-runner-p31-kleene-and-integer-tensor-endpoint-orbit.md): first identify the named high factor, then change basis. The jet substitution here is specifically a characteristic-two identity, not a lift to an adelic tensor or to absolute shtuka.

## Replay

The replay checks 5,456 endpoint parameter pairs at widths 4 through 64, including 288,672 interior comparisons with the original ternary-quotient response, and the width-8,192 rank-one fixture.

```js
console.log((()=>{
const parity=(n,k)=>k>=0&&(n&k)===k?1:0;
function table(P,c){
 let a=Array(P).fill(0);
 for(let k=0;k<P;k++)a[k]=parity(c,k)^(a[k-1]??0)^(a[k-2]??0);
 return k=>a[k]??0;
}
const bit=(x,t)=>Number(x>>BigInt(t)&1n);
const rank=vs=>{const B=new Map;for(let v of vs)while(v){const j=v.toString(2).length;if(B.has(j))v^=B.get(j);else{B.set(j,v);break}}return B.size};
const rawMasks=(P,c,r)=>{
 let U=0n,V=0n;
 for(let k=c;;k=(k-1)&c){if(k<=r)U^=1n<<BigInt(r-k);else V^=1n<<BigInt(P+r-k);if(!k)break}
 return [U,V];
};
function jet(P,v){
 let out=0n;
 for(let u=0;u<P;u++)if(bit(v,u))for(let d=u;;d=(d-1)&u){out^=1n<<BigInt(d);if(!d)break}
 return out;
}
let cases=0,entries=0;
for(const P of [4,8,16,32,64])for(let c=0;c<P;c++)for(let r=0;r<P;r++){
 const a=table(P,c),V=P-c+r+2,[l,w]=rawMasks(P,c,r),J=jet(P,l^w);
 if(!bit(J,c)||(J&((1n<<BigInt(c))-1n)))throw Error("filtration");
 for(let u=0;u<P-2;u++){
  let s=0,t=0;
  for(let k=0;k<=2;k++){s^=a(r-u-k);t^=a(u+k-V)}
  if(s!==bit(l,u)||t!==bit(w,u))throw Error("filter");entries++;
 }
 cases++;
}
const P=8192,N=3933,all=(1n<<BigInt(P))-1n;
const dim=rank(Array.from({length:N},(_,r)=>{const [u,v]=rawMasks(P,P-1,r);return u^v}));
if(dim!==1||rawMasks(P,P-1,0).reduce((a,b)=>a^b)!==all)throw Error("fixture");
return {cases,entries,fixture:{width:P,matching:N,canonicalRank:dim,exceptionalRankAtMost:dim+2}};
})())
```
