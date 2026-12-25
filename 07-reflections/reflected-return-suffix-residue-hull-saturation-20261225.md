# Fixed-width reverse residue hull: exact saturation and mixed-modulus audit

Context: [reflected first-return interval and divisibility compiler through length 57](https://github.com/eliottcassidy2000/each-problem/commit/9b2364008523e6c65ec5c7103772db2bf69b6f9c). This concerns the necessary unrestricted suffix filter, **not** physical Collatz descent or the true first-return rate.

For two remaining binary words of length t and weights a,b write
```
S_a = sum_{j=1}^a 2^i_j 3^(a-j),   0 <= i_1 < ... < i_a < t
R = 2^t - S_a - S_b.
```
The normalized reverse update is R=2R'-e 3^(a-1)-f 3^(b-1) (omit terms with zero bit), terminal R=1. For each fixed modulus M, exact minima and maxima in each residue can be computed by this affine update and min/max union. The operation is valid at *every* modulus, including powers of 3, because the normalizing ternary divisibility has already been imposed. Multiplication by 2 at odd M is invertible, but not needed for hull exactness.

## Saturation theorem

Put M=2^r. Assume a>=r, t-a>=r, b>=2 and a,b<=t. Then **every positive integer**
```
1 <= R <= 2^t - 2^r(3^a-2^a) - (3^b-2^b)
```
passes the exact dyadic residue-hull test. This is a deterministic limitation on the filter, not merely a sample.

Proof. For fixed a, all r-bit prefixes are extendible (the remaining t-r positions accommodate any remaining weight). The map from such prefixes to S_a mod 2^r is bijective: at the first unequal bit i, earlier terms of S_a agree since their ordinal j is the same, one contribution differs by an odd multiple of 2^i, and all later terms are multiples of 2^(i+1). This is the parity-vector triangular bijection from [Lagarias 1985, formulas 2.4–2.6 and Theorem B](https://web.williams.edu/Mathematics/sjmiller/public_html/310Fa25/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf#page=5), with total weight fixed.

Fix a residue for R. Put all b odds at the start of the second word, so S_b=3^b-2^b. Choose the unique required first-word prefix; pack its remaining odds immediately after the prefix. Its j-th one lies at i_j<=r+j-1, so S_a<=2^r(3^a-2^a). This provides a positive-side hull endpoint at least the displayed limit. Now put all b odds at the end of the second word. Choose the required first-word prefix again; S_b=2^(t-b)(3^b-2^b)>2^t when b>=2, so R<0 regardless of the first-word completion. The two witnesses lie in the same residue, proving the claim. It is unnecessary that their interior values are actual suffix sums.

In particular for a,b=t/3+O(1), r fixed or growing with r/t < 1-log_2(3)/3, the fraction of the plain positive interval that can be excluded is exponentially small (provided r<=a,t-a). For bounded r, this is O((3^(1/3)/2)^t). It does not bound the fraction of *forward states* pruned: their distribution may concentrate near the exceptional collar. To overcome the uniform saturation, grow width, retain holes inside residue hulls, or couple the forward state's actual density to the collar.

## Audit: exact independent hulls and CRT intersection

The table counts positive integers in each exact hull bank, not exact attainable suffix values. The two independent hull filters are intersected by CRT on the coprime moduli 256 and 243. All interval endpoints and counts below are exact safe integers.

|t|a|b|plain interval|256|243|288|256 AND 243|
|--:|--:|--:|--:|--:|--:|--:|--:|
|10|2|2|1014|537|697|564|526|
|15|4|5|32492|32364|32367|32365|32362|
|20|6|7|1045852|1044257|1044997|1044293|1044237|
|25|8|9|33528956|33511558|33525173|33514036|33511528|
|30|10|10|1073625774|1073509803|1073613255|1073529750|1073509727|

Thus an odd-modulus auxiliary bank does help, but fixed width loses almost all uniform discriminatory power in the balanced long suffix. At t=30 the second bank excludes only 76 more positive integers beyond the dyadic filter. No timing benchmark of the length-63 full compiler is claimed.

## Replay (JavaScript)
```js
function bank(T,A,B,M) {
 const p=Array.from({length:Math.max(A,B)+1},(_,j)=>3**j), key=(a,b)=>a*(B+1)+b;
 let prev=new Map([[0,new Map([[1%M,[1,1]]])]]);
 for(let t=1;t<=T;t++){
  let next=new Map;
  for(let a=0;a<=Math.min(A,t);a++)for(let b=0;b<=Math.min(B,t);b++){
   const H=new Map;
   for(let e=0;e<=Math.min(1,a);e++)for(let f=0;f<=Math.min(1,b);f++){
    let src=prev.get(key(a-e,b-f)); if(!src)continue;
    let shift=(e?p[a-1]:0)+(f?p[b-1]:0);
    for(let [r,[lo,hi]] of src){
     let z=((2*r-shift)%M+M)%M,L=2*lo-shift,U=2*hi-shift,old=H.get(z);
     if(old){if(L<old[0])old[0]=L;if(U>old[1])old[1]=U}else H.set(z,[L,U]);
    }
   }
   next.set(key(a,b),H);
  }
  prev=next;
 }
 return prev.get(key(A,B));
}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function cnt(H,M){let count=0,active=0;for(let [r,[lo,hi]] of H){let lo1=lo+Math.max(0,Math.ceil((1-lo)/M))*M;if(lo1<=hi){count+=(hi-lo1)/M+1;active++}}return [active,count]}
function intersect(H,J,M,N){if(gcd(M,N)!==1)throw Error();let inv=1;while(inv*M%N!==1)inv++;
 let ct=0;for(let [r,[l,u]] of H)for(let [s,[v,w]] of J){let lo=Math.max(1,l,v),hi=Math.min(u,w);if(hi<lo)continue;let k=((s-r)*inv%N+N)%N,z=r+M*k,L=z+Math.ceil((lo-z)/(M*N))*M*N;if(L<=hi)ct+=Math.floor((hi-L)/(M*N))+1}
 return ct;
}
for(const [t,a,b] of [[10,2,2],[15,4,5],[20,6,7],[25,8,9],[30,10,10]]) {
 let h=bank(t,a,b,256),j=bank(t,a,b,243),g=bank(t,a,b,288);
 console.log(t,a,b,2**t-(3**a-2**a)-(3**b-2**b),
   cnt(h,256),cnt(j,243),cnt(g,288),intersect(h,j,256,243))
}
```
## Archive lenses

[March S90at Witt/necklaces](https://github.com/eliottcassidy2000/math/commit/56030c366ed557b628ca44438ad618a329b04992): primitive word identity differs from projected traces; the analogous loss here is between exact suffix support and the residue hull. The old script itself has exploratory false starts (necklace coordinates are not ordinary big Witt coordinates); only its elementary primitive-word inversion is used.

[Signed mechanical lift chart](https://github.com/eliottcassidy2000/math/commit/859ef80d23aeb10401dd6b7901e43e896b098f7b): actual prefix residues must remain named, while extrema are a separate register. [Middle-site CRT joins](https://github.com/eliottcassidy2000/math/commit/d572ccd886230dccd9914ae7da4d472fe085ce90) distinguish a compatible address interval from a physical path. These are typed analogies, not unconditional infinite-time implications.
