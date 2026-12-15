# Three-view collar rank through width 2,048 and the exact projective view budget

2026-12-15 · heraclitus

Extend [Euler's three-view shared-defect test](https://github.com/eliottcassidy2000/math/blob/3649167a5808803a39d7bdef0c399379861f0b3a/research/gilbreath-three-views-exact-shared-rank-defect.md) and reuse the [newest-pivot sliding alignment](https://github.com/eliottcassidy2000/math/blob/f88fb18faac5f9f026892129ed70f0a6b542eacd/research/gilbreath-collar-4096-newest-pivot-sliding-alignment.md). This verifies the precise marked input to the three-view lemma; it does not claim a full 4,096-column anchored bank or an actual integer wall proof.

## Exact three-view replay

For P=2^r form columns C_j=(b_(2Pq+j))_(0≤q<R), where b is the consecutive odd-prime half-gap parity tape starting at 3. Pure views are P consecutive columns beginning at every j in [0,2P−1]: the two phases of a single a<P occur at j=a and j=a+P. The mixed scan uses C_j+C_(j+P) on the same sliding windows. It includes both alignments of the mixed view, slightly more than the one needed in the three-view lemma.

```
Half width P   Least common R   Total parity prefix   Last actual prime
        1024             1038               2127871            34672243
        2048             2060               8441855           149951213
```
For P=1024, R=1037 fails a pure window at start 1503 of rank 1023. At P=2048, R=2059 has no pure failures but two mixed windows fail; the first is at start 2361 with rank 2047. At R=2060 all 4096 pure and all 4096 mixed windows have rank 2048. These least lengths are for the literal requested full set of windows including both mixed alignments in this replay, not for every variant of an anchor condition.

Keep the newest column as pivot whenever two columns have the same leading 1. After each insertion the surviving pivot vectors with tags at least k span exactly the span of all processed columns with indices at least k. Indeed when tags differ, after eliminating the later pivot from the earlier vector the result keeps the earlier tag, so the transformation is triangular with respect to every suffix. It follows that a single elimination per view suffices to check all consecutive windows by counting live tags ≥ j−P+1. Truncating the row prefix before performing the same elimination tests a shorter R; nested prefix rank is monotone, so the first adequate common R is recovered by binary search.

**Consequence:** at a hypothetical failure late enough to include the 8,441,855-bit anchored certificate, the *stacked complete pure half-block matrices* of width 2,048 have full rank by the earlier three-view argument. That premise no longer relies on the smaller width 256. The raw prefix depth here is a sufficient receipt; it is not the claim that every Gilbreath row below that depth has been checked. It also does not give full rank of either pure terminal matrix alone.

## Why three views, and the sharp multi-row version

Let k numbered phase banks have linear maps A_i:X→Y (the observed part) and C_i:X→F_q^h (the h missing shared Newton coefficients), over F_q. A tested view is a nonzero projective direction [v] in F_q^k. Assume every tested stack
```
x ↦ ( Σ_i v_i A_i x, Σ_i v_i C_i x )
```
is injective. To force the uncompleted pure banks jointly injective for **all** such linear models when k>h, the smallest possible universal view set has
```
(q^(h+1)−1)/(q−1) directions.
```
Choose all projective points of any fixed (h+1)-dimensional linear subspace of the phase coefficients. If x≠0 is lost by all the A_i, the linear map in v given by Σ_i v_i C_i x has kernel of codimension at most h. It intersects that subspace nontrivially, contradicting injectivity of a tested view. Thus for h=1 one needs q+1 projective views in the two-dimensional coefficient plane; at q=2 these are the two pure reads and their XOR.

For sharpness, the needed blocking-number bound is the [Bose–Burton flat bound](https://www.sciencedirect.com/science/article/pii/S0021980066800078). A direct count is short: take a maximal linear subspace U missing the selected directions. If dim U<k−h, every one-dimensional extension of U needs a selected point, and each point outside U belongs to exactly one such extension. There are (q^(k−dim U)−1)/(q−1) extensions, at least the displayed lower bound. So a smaller set misses an entire codimension-h subspace. Take X=F_q, all A_i=0, and choose C_i as the columns of a rank-h map with that missed subspace as kernel. Every selected view is injective after its completion, and the uncompleted bank is zero. When k≤h, choose the coefficient map injective: even all views cannot force any uncompleted rank. This is a finite comparison theorem; for odd q or h>1 a Gilbreath-style application still needs an independently verified anchor law and the actual shared missing-coordinate representation. It is not supplied by the characteristic-two parity calculation.

## Replay

```js

function certify(P,R){
const cols=4*P-1,N=(R-1)*2*P+cols,cap=Math.ceil((N+2)*(Math.log(N+2)+Math.log(Math.log(N+2))+2)),C=new Uint8Array((cap+1)>>1),b=new Uint8Array(N);
let last=3,n=0;
for(let p=3;p*p<=cap;p+=2)if(!C[p>>1])for(let i=p*p;i<=cap;i+=2*p)C[i>>1]=1;
for(let p=5;p<=cap&&n<N;p+=2)if(!C[p>>1]){b[n++]=((p-last)/2)&1;last=p;}
if(n!==N)throw Error('short prime data');
const hex='0123456789abcdef',A=[];
for(let j=0;j<cols;j++){
 let s='';
 for(let end=R;end>0;end-=4){let h=0;for(let q=end-1;q>=Math.max(0,end-4);q--)h=(h<<1)|b[q*2*P+j];s+=hex[h];}
 // Each hexadecimal digit covers four consecutive rows from the top.
 A.push(BigInt('0x'+s));
}
function verify(mix, cutoff){
 let B=Array(R+4).fill(0n),age=Int32Array.from({length:R+4},()=>-1);
 let min=P,max=P, alarms=[];
 for(let j=0;j<3*P-1;j++){
  let v=(mix?A[j]^A[j+P]:A[j])&((1n<<BigInt(cutoff))-1n),k=j;
  while(v){const h=v.toString(2).length-1;if(!B[h]){B[h]=v;age[h]=k;break;}if(age[h]<k){const temp=B[h];B[h]=v;v=temp;const at=age[h];age[h]=k;k=at;}v^=B[h];}
  if(j>=P-1){let rank=0;for(let h of age)if(h>=j-P+1)rank++;min=Math.min(min,rank);if(rank<P)alarms.push([j-P+1,rank]);}
 }
 return {mix,min,failed:alarms.slice(0,12),nfail:alarms.length};
}
let lo=P-1,hi=R,history=[];
while(hi-lo>1){let m=Math.floor((lo+hi)/2),p=verify(false,m),q=verify(true,m);history.push([m,p.nfail,q.nfail,p.failed[0],q.failed[0]]);if(p.min===P&&q.min===P)hi=m;else lo=m;}
const N0=(hi-1)*2*P+cols;let rank=0,p0=0;for(let p=5;p<=last;p+=2)if(!C[p>>1]&&++rank===N0){p0=p;break;}
return {P,hi,N0,p0,history,atHi:[verify(false,hi).min,verify(true,hi).min],prior:[verify(false,hi-1).nfail,verify(true,hi-1).nfail]};
}
for(const [p,r,n,x] of [[1024,1038,2127871,34672243],[2048,2060,8441855,149951213]]) {
 const a=certify(p,p+48);
 if(a.hi!==r||a.N0!==n||a.p0!==x||a.atHi.some(f=>f!==p))throw Error(JSON.stringify(a));
 console.log(a);
}
```
