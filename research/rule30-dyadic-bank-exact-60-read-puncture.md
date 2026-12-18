# The dyadic 64-bank has an exact 60-read puncture for three lies

**Proved for the named parent bank.** [Euler’s 64 equally spaced offsets](https://github.com/eliottcassidy2000/math/blob/78493dba2247507c25e622b06b67e5d657bdde5d/research/rule30-64-dyadic-bank-three-lies.md) at the folded pivot −41 have distance 8. Deleting offsets **0, 3072, 32768, 35840** leaves a 60-read bank of distance at least 7, correcting three arbitrary wrong reports. No 59-read *puncture of this parent bank* works. This does not give a lower bound on unrelated fixed banks. The guaranteed flagged-erasure tolerance of the 64-read parent is not retained at 60 reads.

## Exact puncture dictionary

Number parent offsets by j in Z/64, so the physical offset is 1024j. Translating both candidate phases by 1024 rotates the **difference mask** by one; the wrapping coordinate is complemented for both phases, so its disagreement indicator is unchanged. Thus the small-distance masks are obtained by taking the first phase in 0,…,1023, considering larger second phases, and closing the resulting masks under cyclic rotation. If normalizing one phase produces a smaller other phase, both are in that same representative interval and may be swapped. The distance-8, distance-9, and distance-10 masks have respectively 64, 320, and 896 distinct rotations.

Two omitted coordinates cannot both fall in a distance-eight mask: their common omission would drop that pair to distance six. Make a graph of **compatible** omission pairs by ignoring exactly those forbidden differences. Translating the omitted set, assume it includes index zero. Its 23 possible neighbors are
```
3,4,5,12,18,19,20,21,28,29,31,32,33,35,36,43,44,45,46,52,59,60,61.
```
The rooted clique counts by size 1,2,3,4 are 1,23,57,22, with no clique of size five. This already rules out every deletion of five or more reads. In a four-coordinate clique a distance-nine mask may meet the omitted set at most twice, and distance ten at most three times. All distances at least eleven automatically remain ≥7. Checking these two additional constraints leaves exactly six rooted omission patterns:
```
{0,a,32,a+32},        a = 3,4,12,20,28,29.
```
There are 96 labeled optimal deletion sets by rotation and double counting (six sets through each of 64 coordinates, each set counted four times), in three rotation classes. The parent bank’s distance eight cannot survive any deletion, since one tight distance-eight mask and all its rotations pass through every coordinate. Thus the punctures above have distance exactly seven.

## Replay

~~~js
const N=131072,h=1024,W=new Uint8Array(N),lo=new Uint32Array(N),hi=new Uint32Array(N);
let x=1n;
for(let i=0;i<N;i++){W[i]=Number(x>>41n&1n);x=(x^((x<<1n)|(x<<2n)))&((1n<<42n)-1n);}
for(let a=0;a<N;a++)for(let j=0;j<64;j++)if(W[(a+h*j)&(N-1)])(j<32?lo:hi)[a]|=1<<(j&31);
function pc(x){x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
const T=Array.from({length:11},()=>new Set()), M=(1n<<64n)-1n;
for(let a=0;a<h;a++)for(let b=a+1;b<N;b++){
 const l=lo[a]^lo[b],r=hi[a]^hi[b];let d=pc(l);if(d>10)continue;d+=pc(r);
 if(d<8)throw Error("parent distance");
 if(d<=10)T[d].add((BigInt(r>>>0)<<32n)|BigInt(l>>>0));
}
const R=T.map(s=>{const z=new Set();for(let x of s)for(let j=0;j<64;j++){z.add(x);x=((x<<1n)&M)|(x>>63n);}return [...z];});
if(R.slice(8).map(x=>x.length).join(",")!=="64,320,896")throw Error("orbit counts");
const allowed=Array.from({length:64},(_,i)=>i>0&&!R[8].some(x=>(x&1n)&&((x>>BigInt(i))&1n)));
const n=[],valid=[],best=[];
function count(x){let n=0;while(x){x&=x-1n;n++;}return n;}
function rec(S,A){
 let k=S.length;n[k]=(n[k]??0)+1;let b=S.reduce((x,j)=>x|(1n<<BigInt(j)),0n);
 if([9,10].every(d=>R[d].every(x=>count(x&b)<=d-7))){valid[k]=(valid[k]??0)+1;if(k===4)best.push(S);}
 for(let i=0;i<A.length;i++){const a=A[i];rec([...S,a],A.slice(i+1).filter(b=>allowed[b-a]));}
}
rec([0],Array.from({length:64},(_,i)=>i).filter(i=>allowed[i]));
if(n.slice(1).join(",")!=="1,23,57,22"||valid.slice(1).join(",")!=="1,23,39,6"||
   best.map(x=>x.join(",")).join(";")!=="0,3,32,35;0,4,32,36;0,12,32,44;0,20,32,52;0,28,32,60;0,29,32,61")
 throw Error("puncture census");
~~~

The two separated opposite pairs are not inferred from aggregate Hamming counts: the compatibility graph preserves the named pair differences before the distance-nine and ten tests. Compare [perpendicular Mondrian gluing](https://github.com/eliottcassidy2000/math/commit/5dda6a525d947af355102022ae1505039b0d7bc0) (seam placement affects a global packing), [circular Zeckendorf fiber composition](https://github.com/eliottcassidy2000/math/commit/e38f99997bf436b3cc4e1ef64c14b9763dffc787) (the return rotates actual rows), and [marked Prouhet cyclotomic depth](https://github.com/eliottcassidy2000/math/commit/09003a2e916744ee0312fb7d87cfb4bb42c832bc) (orbit symmetry lets a small exact representative test replace an unstructured large one). These are structural comparisons, not transfers to the Rule 30 center or Gilbreath’s conjecture.
