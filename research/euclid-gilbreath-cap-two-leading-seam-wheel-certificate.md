# A cap-two leading seam, with no global binary reset or parity tail

[Lagrange's corrected leading seam](https://github.com/eliottcassidy2000/math/blob/82d14074ca6bd5003b799d0f4667638a9be122f4/research/lagrange-gilbreath-zero-tail-reads-and-deep-shell-marks.md) stitches the wall at a genuinely binary row. It can stitch **earlier**, at a capped-two row, without asking for any downstream driver parities.

Let a be the normalized half-gaps, g the original leading wall with g_0=1. Then g_(r+1)=|g_r−2(Δ^r a)_0|. Suppose Δ^R a has cap at most 2. Let z be any index of an odd entry on that row, hence of a strict value 1. For every depth d≥z, the leading cone in Δ^R a contains index z: its entire value cannot be 2 by the extreme-shelter lemma. So (Δ^(R+d) a)_0 is binary. Checking g up to R+z uses only the first R+z half-gaps, and now forces every subsequent wall entry to be 1. Only leading cones are constrained; later rows need not be globally binary. The leftmost odd site z is read by the already-supplied top parity via Pascal transport. If no odd site exists this particular seam is unavailable.

## A finite proof schedule with ordinary one-level drops only

Use [the two free wheel cap drops](https://github.com/eliottcassidy2000/abstract-structures/blob/53d50e8b777d4f7908ba6ca6be267370d0ca2750/abstract-concepts/gilbreath-two-free-wheel-cap-drops-and-laminar-fault-repair.md) for top caps 77,74,66,57,43,36, then pay only for strict marks hitting odd target windows at odd internal caps. At even caps an odd site is already strict, and advancing by the longest zero run of the current parity row is sufficient. The odd target interval system is stabbed optimally by choosing the rightmost allowable strict site in the first uncovered interval. A strict witness consists of its known parity and a single additional bit separating it from the parity-matched extreme. A generated actual binary row146 can make those witness bits cheap to *find*; it is not given to the verifier and there is no assumed reset. No deeper jump from an individual strict mark is used.

For all but the last step take K=floor(n/B) for prefix length n and verified top cap B. At the last choose K=235 and stop at the verified exact head:
```
n        B   K      cap-two row R   first odd z   next head   height marks
1048576 77  13617  504518          0             504518      2146
504518  77  6552   243090          4             243094      2146
243094  74  3285   115580          2             115582      1960
115582  66  1751    54751          3              54754      1550
54754   57  960     26287          3              26290      1161
26290   43  611     12470          0              12470       650
12470   36  235      3971          0               3971       711
```
The first two paid shells share the same row-7 source at cap 75. Their first banks take 76 marks each if kept separate, but 116 together by stabbing their union. Thus 10,324 separate height marks become **10,288 marks**. The remaining exact head is **3,971 half-gaps** through prime 37,529; its actual binary row is at depth 51 and its original leading wall is checked through there. The greedy cap cover of the eight named endpoints takes **119,361 forward witness primes** from the exact base (counts 1484,2208,3550,6928,13783,28570,62838), with jumps at most 2B. The top parity tape and prefix indexing are separate inputs. This is a reduction from the compared 10,480-height-bit, 4,009-gap schedule, not a claim of optimality.

Alternatively continuing with K=floor(n/B) for all eight steps gives **10,454** after the same sharing and a shorter exact base of **2,732 gaps**, through 24,691. Its cap witness count is 119,558. Both schedules use cap-two rows and direct head stitching, not per-endpoint tail counts. This is finite verification, not a uniform cap on new ranges.

## Replay

```js
const M=16290089,N=1<<20,c=new Uint8Array(M+1),p=[];
for(let q=3;q*q<=M;q+=2)if(!c[q])for(let t=q*q;t<=M;t+=2*q)c[t]=1;
for(let q=3;q<=M;q+=2)if(!c[q])p.push(q);
const A=Uint8Array.from({length:N},(_,i)=>(p[i+1]-p[i])/2),cap=new Uint8Array(N+1),top=new Uint32Array(N>>>5);
for(let j=0;j<N;j++){cap[j+1]=Math.max(cap[j],A[j]);if(A[j]&1)top[j>>>5]|=1<<(j&31);}
const early=[A];
function actual(d){while(early.length<=d){const b=early.at(-1),z=new Uint8Array(b.length-1);for(let j=0;j<z.length;j++)z[j]=Math.abs(b[j+1]-b[j]);early.push(z);}return early[d];}
const get=(b,j)=>(b[j>>>5]>>>(j&31))&1;
function shell(n,K,stop){
 const b=top.slice(0,Math.ceil(n/32));let len=n,total=0,depth=0; const B=cap[n];
 function advance(h){for(let i=1;i<=h;i*=2)if(h&i){
  const d=i>>>5,s=i&31, end=Math.ceil((len-i)/32);
  for(let j=0;j<end;j++){let a=b[j+d],t=b[j+d+1];b[j]^=s?((a>>>s)|(t<<(32-s))):a;}len-=i;
 }depth+=h;}
 const wheel={77:7,74:10,66:5,57:8,43:2,36:5};const free=wheel[B]?2:1;advance(wheel[B]??1);
 for(let C=B-free;C>stop;C--){
  if(C&1){
   const old=b.slice(),origLen=len,exact=depth>=146?null:actual(depth);advance(K);
   if(len<=0)return null;
   for(let j=0;j<len;){while(j<len&&!get(b,j))j++;if(j===len)break;let z=j+K;
    while(z>=j&&!(exact?(exact[z]>0&&exact[z]<C):get(old,z)))z--;
    if(z<j)throw Error('missing strict witness');total++;j=z+1;
   }
  }else{
   let h=0,t=0;
   for(let k=0;k<Math.ceil(len/32);k++){
    const last=Math.min(32,len-32*k);let w=b[k];if(last<32)w&=(2**last-1);
    let prev=-1;while(w){let at=31-Math.clz32(w&-w);h=Math.max(h,(prev<0?t:0)+at-prev-1);prev=at;w&=w-1;}
    t=(prev<0?t:0)+last-prev-1;
   }
   h=Math.max(h,t);advance(h);if(len<=0)return null;
  }
 }
 let z=0; if(stop===2){while(z<len&&!get(b,z))z++;if(z===len)return null;}
 return {n,B,K,row:depth,z,head:depth+z,bits:total};
}
function run(f,stop){let n=N,bits=0,rows=[];
 for(;;){const K=Math.floor(n/Math.ceil(f*cap[n]));if(K<146)break;const s=shell(n,K,stop);if(!s||s.head>=n)break;rows.push(s);bits+=s.bits;n=s.head;}
 let w=1,depth=0;
 while(depth<n){if(w!==1)throw Error('bad wall');const b=actual(depth);let max=0;for(let j=0;j<n-depth;j++)max=Math.max(max,b[j]);if(max<=1)break;w=Math.abs(w-2*b[0]);depth++;}
 return {f,stop,bits,n,prime:p[n],depth,rows};
}

const first=run(1,2).rows.slice(0,6);
const sum=first.reduce((a,x)=>a+x.bits,0);
const row=shell(12470,235,2);
const table=first.concat([row]);
const n=row.head, spans=[n,...table.slice().reverse().map(x=>x.n)];
const B=table.slice().reverse().map(x=>x.B), cover=[];
for(let k=0;k<B.length;k++){
 let i=spans[k],end=spans[k+1],cnt=0;
 while(i<end){let j=i+1;while(j<end&&p[j+1]-p[i]<=2*B[k])j++;
  if(p[j]-p[i]>2*B[k])throw Error("cap");i=j;cnt++;}
 cover.push(cnt);
}
const banks=[[N,13617],[504518,6552]].map(([n,K])=>{
 const b=A.slice(0,n).map(x=>x&1);let len=n;
 for(let d=1;d<=7+K;d*=2)if((7+K)&d){
  for(let i=0;i<len-d;i++)b[i]^=b[i+d];len-=d;
 }
 return [b.subarray(0,len),K];
});
let union=0,mark=-1;const cursors=[0,0],src=actual(7);
for(;;){
 let choice=-1,right=Infinity;
 for(let i=0;i<2;i++){const [b,K]=banks[i];while(cursors[i]<b.length&&!b[cursors[i]])cursors[i]++;
  if(cursors[i]<b.length&&cursors[i]+K<right){right=cursors[i]+K;choice=i;}}
 if(choice<0)break;
 const left=cursors[choice]++;
 if(mark>=left)continue;
 mark=right;while(mark>=left&&!(src[mark]>0&&src[mark]<75))mark--;
 if(mark<left)throw Error("strict source");
 union++;
}
let lead=1,headBinary=0;
for(;headBinary<n;headBinary++){
 if(lead!==1)throw Error("wall");
 const b=actual(headBinary);
 if(b.subarray(0,n-headBinary).every(x=>x<=1))break;
 lead=Math.abs(lead-2*b[0]);
}
if(!actual(146).every(x=>x<=1))throw Error("mark-generator check");
console.log({table,n,prime:p[n],headBinary,union,
  marks:sum+row.bits-152+union,cover,witnesses:cover.reduce((a,b)=>a+b)});

```
