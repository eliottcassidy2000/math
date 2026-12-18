# A 59-read fixed bank for three lies by one off-grid insertion

The [60-read puncture](rule30-dyadic-bank-exact-60-read-puncture.md) was best within the equally spaced 64-read parent. Go outside that parent: remove indices **0, 4, 16, 32, 36, 50** from its grid of physical offsets 1024j and insert the single **off-grid offset 5117**. This leaves 59 fixed distinct reads. Its exact distance is seven, hence it corrects three arbitrary wrong replies.

The punctured parent has twelve compared phase pairs at distance six in the verification (the count includes shifted representatives). The one off-grid read separates all of them. The verification is not a test of only the heuristic search’s representative witness masks: it checks **every actual phase pair** at original distance ≤12 by simultaneous subgroup translation, including distinct pairs originally having the same disagreement mask. An original distance ≥13 can lose at most six from deleting six reads, so cannot fail. After normalizing one phase below 1024, swap endpoints if necessary; rotating its actual difference mask by j accompanies translation of each physical phase by 1024j, which is also applied before computing the inserted coordinate. A simultaneous half-period shift complements both inserted bits, so j=0,…,63 suffices. There are 250 close normalized pairs and 16,000 exact rotated comparisons. No global optimum for three lies is claimed.

~~~js
console.log((()=>{
const G=[0,4,16,32,36,50],s=5117;
const N=131072,h=1024,M=(1n<<64n)-1n,W=new Uint8Array(N),lo=new Uint32Array(N),hi=new Uint32Array(N);
let x=1n, checks=0, tight=0,bad=[],minimum=Infinity,baseHits=0;
for(let i=0;i<N;i++){W[i]=Number(x>>41n&1n);x=(x^((x<<1n)|(x<<2n)))&((1n<<42n)-1n);}
for(let i=0;i<N/2;i++)if(W[i]===W[i+N/2])throw Error("half period");
for(let a=0;a<N;a++)for(let j=0;j<64;j++)if(W[(a+h*j)&(N-1)])(j<32?lo:hi)[a]|=1<<(j&31);
function p(x){x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
for(let a=0;a<h;a++)for(let b=a+1;b<N;b++){
 const l=lo[a]^lo[b],r=hi[a]^hi[b];let d=p(l);if(d>=13)continue;d+=p(r);if(d>=13)continue;
 if(d<8)throw Error("parent");
 let z=(BigInt(r>>>0)<<32n)|BigInt(l>>>0);baseHits++;
 for(let j=0;j<64;j++){
  let dist=d;for(const i of G)dist-=Number((z>>BigInt(i))&1n);
  const A=(a+h*j)&(N-1),B=(b+h*j)&(N-1);
  if(dist===6)tight++;
  dist+=W[(A+s)&(N-1)]^W[(B+s)&(N-1)];checks++;
  if(dist<minimum)minimum=dist;
  if(dist<7)bad.push([A,B,dist,a,b,j]);
  z=((z>>1n)|(z<<63n))&M;
 }
}
return {bad:bad.slice(0,20),nBad:bad.length,checks,tight,minimum,baseHits};
})());
~~~
