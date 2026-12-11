# A spacer-free error-correcting score tape for the physical +2 switch

**Proved.** In the same fixed-order height and full dyadic residue family,
one can store a separate tag in k consecutive A/B contacts, with only
two B contacts at each end of the block. After e replacements of entries
in either endpoint's unlabelled outdegree multiset, the tag is recovered.
The code has at least 2^(k−2e ceil(log2(k+3))) words. For fixed e, one
uses b+O_e(log b) contact vertices for b tag bits, rather than three
vertices per coded bit.

## 1. Treat overlap as a binary derivative

Use the exact score transfer from [Ramanujan's decoder](ramanujan_chanpak_reserved_tape_unlabelled_score_decoder_20261211.md)
and the independent three-read setup of [Cauchy's protected tags](https://github.com/eliottcassidy2000/math/commit/c87654103d0a2c7b4c307f2e85d7fa520f9967a9).
After the p-contact height head insert BB, the k-contact tag, and BB.
Then use the twelve repair/guard contacts and runs A^r B^s of total
length L. Include the six initial B contacts when numbering contacts from
zero, so the tag starts at j0=p+8, and the total contact count is
m=22+p+k+L.

Relative to the all-B score histogram at the same order, a B-to-A switch
at j removes one at E_j+2 and adds one at E_j, with E_j=m+5−j. Read
the k+2 consecutive bins E_(j0)+2−i, 0≤i≤k+1, in descending order.
Only indices j from j0−2 to j0+k+1 could affect these bins, and
the four exterior indices are the prescribed B guards. The bins begin
at L+k+21 and end at L+20. The shifted pivot degrees are at most
p+k+r+18 and so lie below them as soon as s≥p+k−1; the unshifted
pivots also lie below. There is thus no suffix-dependent nuisance in
these coordinates, and the same histogram occurs on both edit sides.

Now subtract the all-B counts and reduce modulo two. The k+2-bit read is

    y_i = z_i + z_(i−2)   in F_2,

where z_i=0 outside the tag. Thus overlap is useful: multiplication by
1+X² embeds the k-bit tag space in a k+2-bit binary space. Invert
after decoding by the recurrence z_i=y_i+z_(i−2). Each replacement
of a degree changes at most two projected parity bits, regardless of
where the removed and inserted entries lie.

## 2. A code for the projected histogram

Take h=ceil(log2(k+3)), and choose k+2 distinct nonzero elements
beta_i of F_(2^h). Require that the projected tag y satisfy the
following 2e field checks:

    sum_i y_i beta_i^j = 0,   j=1,3,...,4e−1.

These are at most 2eh binary linear constraints on the original k
contact bits. If a nonzero valid word had weight t≤4e, its field
syndromes for all exponents 1,...,t would vanish: the even ones are
squares of earlier syndromes. But the first t rows restricted to its
t occupied columns give an invertible Vandermonde matrix, times a
nonzero diagonal, a contradiction. Hence projected distance is at least
4e+1, sufficient for 2e wrong projected parity bits and therefore for e
degree replacements. For fixed e one may decode by looking up the
syndrome of the at most 2e flipped positions.

The degree-read proof does not rely on any distribution of tags, suffix
choices, or corrupted degrees. This is not an optimal redundancy lower
bound. In particular the two parity classes already impose two structural
checks which one might exploit for a shorter code.

## 3. All three reads coexist

In [Hadamard's full dyadic dial](https://github.com/eliottcassidy2000/math/commit/ebbb75d8d8efea5df3e3f55b42e5238ed1cf5b07)
apply the arbitrary-head guarantee to the whole p+k+4-contact prefix,
including the tag. For prescribed precision d≥5, take
T=max(8,d,p+k+4), Q=2^(d−5), and choose L≡0 mod16 with
L≥2T+2Q−1. Requiring r,s≥T leaves Q consecutive slots of each parity
and keeps the pivots below the tag bins. The chosen height approximation
from the first p contacts is still O((3/4)^p): later contacts can change
a first visit only when the earlier head missed the bin, and the final
B run seals last visits. All parameters have the same order
32+p+k+L, and the lower and upper Hamilton counts differ by exactly two.
As before, choosing one lower residue class mod four gives
|code|·2^(d−2) vertex-disjoint ordinary metagraph edges in a fixed height
band.

## Replay

Rebuild the two endpoint outdegree lists and the binary projection.
Two finite-field fixtures test all projected error masks of weight at
most 2e on 192 tag/head/run settings (1,486,752 error checks).

```js
const seed=[[3,5,6,8],[0,4,5,6,8],[0,1,3,6],[1,4],[0,2,5,6,7,8],[2,3,6],[3],[0,1,2,3,5,6],[2,3,5,6,7]];
function hist(U,side){
 const w="BBBBBB"+U,N=10+w.length,ds=seed.map(a=>a.length).concat(Array(N-9).fill(0));
 if(side){ds[1]--;ds[0]++;}
 ds[9]=5;for(const i of [0,1,4,8])ds[i]++;
 for(let j=0;j<w.length;j++){
  const v=10+j,A=w[j]==="A";
  for(const u of [0,1,3,4,8])ds[u===3||(!A&&(u===0||u===1))?v:u]++;
  ds[v]+=5+w.length-1-j;
 }
 const F=Array(N).fill(0);for(const d of ds)F[d]++;
 return F;
}
// Binary field F_32, with x^5+x^2+1; x has order 31.
function times(a,b){let o=0;while(b){if(b&1)o^=a;b>>=1;a<<=1;if(a&32)a^=37}return o}
function power(a,b){let o=1;while(b){if(b&1)o=times(o,a);b>>=1;a=times(a,a)}return o}
function pop(w){let n=0;while(w){w&=w-1;n++}return n}
const Y=z=>z^(z<<2), assert=(q,msg)=>{if(!q)throw Error(msg)};
function fixture(k,e){
 const columns=Array.from({length:k+2},(_,i)=>{
  let q=0;for(let j=0;j<2*e;j++)q|=power(power(2,i),2*j+1)<<(5*j);
  return q;
 });
 const S=z=>columns.reduce((a,c,i)=>a^((z>>i&1)?c:0),0);
 const piv=[],free=[];
 for(let i=0;i<k;i++){
  let z=1<<i,s=S(Y(z));
  for(let j=2*e*5-1;j>=0;j--)if(s>>j&1){
   if(!piv[j]){piv[j]=[z,s];break;}
   z^=piv[j][0];s^=piv[j][1];
  }
  if(!s)free.push(z);
 }
 let C=[0];for(const z of free)C=C.concat(C.map(x=>x^z));
 assert(C.length>=2**(k-10*e),"dimension");
 for(const z of C)assert(!S(Y(z))&&(!z||pop(Y(z))>=4*e+1),"code");
 const E=new Map;
 function masks(i,w,z){
  const q=S(z);assert(!E.has(q),"error collision");E.set(q,z);
  if(w)for(let j=i;j<k+2;j++)masks(j+1,w-1,z|(1<<j));
 }
 masks(0,2*e,0);
 const pick=C.filter((_,i)=>i%Math.max(1,Math.floor(C.length/8))===0);
 let scores=0,errors=0;
 for(const z of pick)for(const head of ["","A","ABB","BAAB"])for(const r of [3,12,29]){
  const s=head.length+k+3,L=r+s;
  const tag=Array.from({length:k},(_,i)=>z>>i&1?"A":"B").join("");
  const word=head+"BB"+tag+"BB"+"AABAABBAAABA"+"A".repeat(r)+"B".repeat(s);
  const a=hist(word,0),b=hist(word,1),ref=hist("B".repeat(word.length),0);
  assert(a.join()===b.join(),"blind edit");
  let read=0;for(let i=0;i<k+2;i++)read|=((a[L+k+21-i]-ref[L+k+21-i])&1)<<i;
  assert(read===Y(z),"raw projected tag");scores++;
  for(const err of E.values()){
   const corrupted=read^err;
   assert((corrupted^E.get(S(corrupted)))===Y(z),"corruption");errors++;
  }
 }
 return {k,e,dimension:free.length,errors,scores};
}
console.log(fixture(18,1),fixture(23,2));
```
