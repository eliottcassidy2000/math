# Refining the 35-lane certificate: three extra reads are necessary and sufficient

The [35-lane optimum](https://github.com/eliottcassidy2000/math/blob/5853ad2434f2a0a25ea79dda8cbeee9f6eb2a8fb/research/gilbreath_pascal_35_lane_information_optimum_20261214.md) solves the 35-driver target at prime 84,047. The [meet-closure equality criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/5372290cd58f5d83dee261d682bf473db34e1a1d/cards/marked-ray-escape/pascal-raw-read-saturation-meet-closure.md) and [odd-bucket decomposition](https://github.com/eliottcassidy2000/math/blob/05b7b6b1b66a4b1ff7fdd3641fbe41b07d515261/research/gilbreath_pascal_information_equality_meet_closed_buckets_20261214.md) explain its equality structure. Here retain the existing 35-lane transcript and ask what it costs to certify a higher count. This is an exact **refinement** optimum, not a global minimum for the 37-driver target if previous reads may be discarded.

## Refinement of meet-closed reads

For an AND-closed read set Q, each covered output belongs to the bucket indexed by its least Q-superset. These owner parities are the restricted zeta inversion of the observed lanes. The least compatible output weight is the number of odd buckets; attain it by putting one 1 in each odd bucket and none elsewhere. This applies equally when some buckets are even.

Suppose adding lane u preserves meet closure. If u has no old owner, it adds only a new bucket of previously uncovered positions. If u has old owner v, it splits *only* that bucket. Indeed intersect u with any other old owner w. If w contains u then the least such owner is v; if w does not, the intersection is a strictly smaller old read and no element in the bucket of w can lie under u. Thus each refinement preserves the XOR of the old bucket and adds either zero or two paid drivers if that bucket was already covered. In particular a single subdivision of an odd bucket cannot improve the certificate.

Without assuming meet closure, even **any one additional linear parity query** cannot improve a fully covering all-odd partition: if the query differs on two members of one bucket, choose the single 1 in that bucket to adjust the answer, leaving one 1 in each others. If it is constant on each bucket, the answer was already determined. This is a distinction between a useful read and a useful read at this specific near-minimal transcript.

## Actual 35→37 refinement with 38 lanes

The published Q already includes lane 511, the parity of the entire 512-output block. Its value is 1. Therefore any refinement that certifies 36 simultaneously certifies 37: all completions still have odd total weight.

Can two new reads suffice? If so, 37 reads certify 37, which by the equality criterion requires an AND-closed extension with all 37 owner buckets odd. Among all off-Q lanes there are 22 individually admissible meet-preserving insertions. Exactly 265 unordered pairs yield a meet-closed two-lane extension. Every one still has **35** odd buckets. Consequently **three extra lanes are necessary**, even for adaptive refinement with free unread bits.

Three suffice: read lanes **0,8,32**. Their observed parities are **0,1,1**. The old bucket of 40 is the square {0,8,32,40}; the other 34 buckets are untouched. The three reads split this square into four singletons, and the observed output bits are 0,1,1,1, replacing one guaranteed driver by three. Thus 38 raw lanes, or 608 label bits, certify 37 paid drivers while retaining all 35 prior reads. These are not the same 38 lanes as the parallel-square observer. In the original calibration this is available as a 74-unit binary payment, rather than 70; the separate late deficit and old wall conditions are unchanged.

The finite conclusion is that extending this particular transcript to 36/37 paid drivers costs exactly three more lanes. It does not rule out a different 36- or 37-lane transcript attaining a higher count.

## Exact replay

```js
const W=512,N=8192,p=[],sieve=new Uint8Array(110000);
for(let p0=2;p.length<N+3;p0++)if(!sieve[p0]){
 p.push(p0); for(let v=p0*p0;v<sieve.length;v+=p0)sieve[v]=1;
}
const lane=Array.from({length:W},(_,v)=>{
 let b=0;for(let j=0;j<16;j++)b^=((p[N-j*W-v]-1)>>1)&1;return b;
});
const Q=[40,41,42,56,57,58,104,106,120,122,168,170,184,185,186,187,248,249,250,251,252,253,254,255,296,312,313,504,505,506,507,508,509,510,511];
const meet=A=>{let S=new Set(A);return A.every(x=>A.every(y=>S.has(x&y)));};
function odd(A){let paid=[];for(let u of A.slice().sort((x,y)=>x-y)){
 let b=lane[u];for(let v of paid)if((u&v)===v)b^=1;if(b)paid.push(u);
}return paid;}
const available=Array.from({length:W},(_,i)=>i).filter(i=>!Q.includes(i));
let trials=0;for(let i=0;i<available.length;i++)for(let j=i+1;j<available.length;j++){
 let A=Q.concat(available[i],available[j]);if(!meet(A))continue;trials++;
 if(odd(A).length!==35)throw Error("pair");
}
const A=Q.concat([0,8,32]), paid=odd(A);
if(p[N]!==84047 || lane[511]!==1 || !meet(Q) || odd(Q).length!==35 ||
   available.filter(v=>meet(Q.concat(v))).length!==22 ||
   trials!==265 || !meet(A) || paid.length!==37 ||
   [0,8,32,40].map(v=>+paid.includes(v)).join()!=="0,1,1,1")
 throw Error("calibration");
```
