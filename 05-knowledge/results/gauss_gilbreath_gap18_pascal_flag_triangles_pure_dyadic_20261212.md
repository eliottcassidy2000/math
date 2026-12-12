# Every comparison-flag triangle is a dyadic stride

[Shannon’s comparison flags](https://github.com/eliottcassidy2000/math/commit/cd25b856857832997dd82c3442e36913ce69a22a) are characters represented in the truncated ring F₂[D]/D^d by f(k,i)=D^k(1+D)^i, with d=r+1 and M_k the least power of two at least d−k. For row k, the shift is defined modulo M_k. [Shannon's moment calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797073709020909) found zero-XOR triples at depth 123. The uniform classification is:

**Two distinct row-k shifts i,j add to a flag at any higher row if and only if the shifts differ by a signed power of two modulo M_k.** Write the pair in a positive step order, (i,i+h) mod M_k, with h a power of two and k+h<d. The higher flag is exactly f(k+h,i), where i is reduced modulo M_(k+h). If there are two possible orders (h=M_k/2), they produce the same higher flag. Every zero-XOR triple has exactly two lowest-row terms, so this lists all of them. In particular a wraparound relation is not a second family; it is a stride on the cyclic shift clock.

## Proof

Let F=d−k, S=1+D, and choose representatives i<j in [0,M_k). Write j−i=h m with h a power of two and m odd. The leading term of S^(j−i)+1 is D^h. If h≥F, the difference is zero (impossible for distinct representatives); otherwise the only possible higher row is k+h. The upshift equation mod D^(F−h) is

    S^(l−i) = E_m(D^h),  E_m(X) = ((1+X)^m+1)/X.

If F−h≤h, then M_k=2h, and m=1. Otherwise the left side can contain only h-spaced terms in this precision only when l−i is divisible by h: any lower nonzero bit of the exponent would yield a first nonconstant term at a degree less than h. Thus comparison reduces to asking whether E_m(X) is a power of 1+X modulo X^n for n=ceil((F−h)/h).

If m=1 there is nothing to check. If m≡1 mod 4, put s=v₂(m−1)≥2. By Lucas parity the first nonconstant term of E_m is X^(2^s−1). This degree is not a power of two, while the first nonconstant term of any power of 1+X is at a power of two. Therefore it fits in the truncated ring precisely when n≤2^s−1; in that case it is 1. If m≡−1 mod4, put s=v₂(m+1)≥2. The coefficients of E_m are all 1 through degree 2^s−2 and then 0 at degree 2^s−1. Matching the coefficients at 1,2,4,…,2^(s−1) forces the corresponding exponent bits to all be 1, so the next term would be 1 and matching fails there. Up through degree 2^s−2 it matches (1+X)^(-1) as a formal power series. Thus either case fits exactly when h·2^s≥F. Equivalently m is +1 or −1 modulo M_k/h. Undoing the reduction gives the stated stride result. The constructive relation itself is simply f(k,i)+f(k,i+h)=f(k+h,i).

## A fast exact third moment and a universal asymmetry

Let w(k,i) be the number of address occurrences at that reduced flag (zero if absent). Loop over the occupied shifts in each row and dyadic strides h with k+h<d. For each step from i to i+h whose three flags occur, add w(k,i)w(k,i+h)w(k+h,i), reducing shifts at the corresponding precision, counting an antipodal pair only once. This needs O(log d) lookups per distinct flag, rather than all pairs. The weighted total W gives the third central moment of the number of enabled addresses exactly as **−3W/4**: center each binary flag as −χ/2, where χ is its signed character; the third moment keeps precisely the six orders of each XOR triple.

For **every r≥4 and T≥r** this third moment is strictly negative. Among k=r−2 and r−1, one makes T+1−k odd. Its shifts 0 and 1 occur, as does shift 0 in row k+1. These three give a positive triangle weight and no triangle contributes with the opposite sign. Thus even complement symmetry fails for all these uniform phase schedules, despite the pairwise independence of distinct flags. This concerns the *schedule*, not the arithmetic comparison outcomes or prime-gap distribution.

| Flat row r | Apex T | Distinct triples | Weighted W |
|---:|---:|---:|---:|
|93|117|2410|9084|
|93|122|2539|13148|
|92|123|2298|8588|
|92|127|2864|11328|
|92|128|3296|12608|
|92|145|2539|27864|
|92|180|1507|46224|

The depth-123 weight agrees with Shannon and gives third central moment −6441.

## Replay

The direct truncated-polynomial control tests 7,111,746 pairs, covering every row and shift pair through d=95. The sparse stride loop then builds the table without scanning all address pairs.

```js

const sub=n=>{const a=[];for(let i=n;;i=(i-1)&n){a.push(i);if(!i)return a;}};
const m2=n=>2**Math.ceil(Math.log2(n));
function rows(r,T){
 return Array.from({length:r+1},(_,k)=>{
  const M=new Map;if(k<2)return M;
  const m=m2(r+1-k);
  for(const i of sub(T+1-k)){const j=i%m;M.set(j,(M.get(j)??0)+1);}
  return M;
 });
}
function triangles(r,T){
 const G=rows(r,T);let n=0,w=0;
 for(let k=2;k<r;k++){
  const m=m2(r+1-k);
  for(let h=1;k+h<=r;h*=2){
   const p=m2(r+1-k-h);
   for(const [i,x] of G[k]){
    const j=(i+h)%m;
    if(h*2===m&&i>j)continue;
    const y=G[k].get(j),z=G[k+h].get(i%p);
    if(y&&z){n++;w+=x*y*z;}
   }
  }
 }
 return [n,w];
}
function poly(k,i,d){let v=0n;for(const s of sub(i))if(k+s<d)v|=1n<<BigInt(k+s);return v;}
let tests=0;
for(let d=3;d<=95;d++)for(let k=2;k<d;k++){
 const M=m2(d-k),V=Array.from({length:M},(_,i)=>poly(k,i,d));
 const tab=new Set,loc=new Map;
 for(let h=1;k+h<d;h*=2){
  const N=m2(d-k-h);
  for(let l=0;l<N;l++)tab.add(poly(k+h,l,d));
 }
 for(let i=0;i<M;i++)for(let j=i+1;j<M;j++){
   let t=j-i,h=t&-t;
   const expected=k+h<d&&(t===h||t===M-h);
   const v=V[i]^V[j];
   if(tab.has(v)!==expected)throw Error("triple criterion");
   if(expected&&v!==poly(k+h,t===h?i:j,d))throw Error("shift witness");
   tests++;
 }
}
console.log({tests,table:[[93,117],[93,122],[92,123],[92,127],[92,128],[92,145],[92,180]].map(([r,T])=>[r,T,...triangles(r,T)])});

```
