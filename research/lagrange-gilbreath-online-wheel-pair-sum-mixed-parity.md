# Online mixed-parity pair sums without querying hidden midpoints

Take the same 262,144 consecutive-prime half-gaps from 3 to 3,681,151. Instead of the [offline wheel-only bank](https://github.com/eliottcassidy2000/math/blob/970a8f3f6d605be27815bf6198052d08e63ff08a/research/lagrange-gilbreath-wheel-mixed-parity-pair-sums-through-128.md), discover the bank by querying prime positions. In the named-position model, a pair sum costs its outer endpoint queries, and revealing its split costs an extra midpoint query. Query no parity or band. This is the pair-sum analogue of [online coarse-band acquisition](https://github.com/eliottcassidy2000/math/blob/534888b9172107a6579c1a43de01eb54c5efcdbe/research/gauss-gilbreath-row110-online-109517-unread.md), with different observations and a different target.

**Result.** The policy proposes 1,993 mixed-parity pairs, then queries just two of those midpoints when their certification fails. It leaves 1,991 named prime positions unqueried, with 260,154 distinct position queries in total, including the outermost positions. All successful pairs really admit both parities under the wheel through 47. More than 2^3602 combinations survive, and each one keeps the leading wall through depth 128, the odd binary lane and cap 2 at 110, and the binary row at 128. No claim of oracle savings for sequential prime generation, and no infinite renewal claim.

## Policy and proof

Read left to right. After the first 128 gaps, try a pair whenever its start is at least 130 past the previous proposal. Query the pair's outer positions. If positive splits with both parities survive the wheel, keep its midpoint unqueried and put the smallest allowed split into the provisional tape; otherwise query the midpoint and move past the pair. Elsewhere read exact positions. Local checks enumerate every legal split. If one fails, query the midpoint; if not, leave it unread.

Importantly, the provisional tape **need not pass**. The local tests must replay all the way to the deadline, even if two outputs have already coalesced: they might have coalesced onto a bad provisional baseline. The full spacing ensures the differing raw slice of one proposal cannot affect a cone belonging to another through depth 128. The final verifier regenerates the representative triangle and checks every retained option. This proves the claim for the full Cartesian product, while the query trace independently proves the midpoint was not used to pick its own omission.

```js
function replay(){
const N=262144,D=128, F=new Uint8Array(3700000),p=[];
for(let i=3;p.length<=N;i+=2)if(!F[i]){p.push(i);for(let j=i*i;j<F.length;j+=2*i)F[j]=1;}
const asked=new Uint8Array(N+1); const ask=i=>{asked[i]=1;return p[i]};const NQ=[3,5,7,11,13,17,19,23,29,31,37,41,43,47];
const raw=new Int16Array(N), proposals=[];
let i=0;while(i<N){
 const u=ask(i);
 if(i>=128&&i+1<N&&(proposals.length===0||i-proposals.at(-1)[0]>=130)){
 const s=(ask(i+2)-u)/2, opts=[];
 for(let x=1;x<s;x++){const z=u+2*x;if(NQ.every(q=>z===q||z%q))opts.push(x);}
 if(opts.some(x=>(x^opts[0])&1)){proposals.push([i,s,opts]);raw[i]=opts[0];raw[i+1]=s-opts[0];i+=2;continue;}
 // If the look-ahead pair is rejected, close it; do not shift into its already revealed endpoint.
 const x=(ask(i+1)-u)/2;raw[i]=x;raw[i+1]=s-x;i+=2;
 }else{raw[i]=(ask(i+1)-u)/2;i++;}
}
const R=[raw];for(let t=1;t<=D;t++)R.push(R[t-1].slice(1).map((v,i)=>Math.abs(v-R[t-1][i])));
const lane=1;const height=(i,v)=>v>1;const a=new Int16Array(D+4),b=new Int16Array(D+4);
function test(i,x,y){
 let A=a,B=b,lo=i,hi=i+1;A[0]=x;A[1]=y;
 for(let t=1;t<=D;t++){
  const r=R[t-1], l=Math.max(0,lo-1), h=Math.min(hi,r.length-2);
  for(let j=l;j<=h;j++){
   const u=j<lo?r[j]:A[j-lo],v=j+1>hi?r[j+1]:A[j+1-lo];
   const z=Math.abs(u-v);B[j-l]=z;
   if((j===0&&z>1)||(t===D&&height(j,z))||(t===110&&z>(j%2===lane?1:2)))return false;
  }
  let same=true;for(let j=l;j<=h;j++)if(B[j-l]!==R[t][j]){same=false;break;}
  let prev=A;A=B;B=prev;lo=l;hi=h;
 } return D;
}



const retained=[];
for(const [i,s,opts] of proposals){
 if(opts.every(x=>test(i,x,s-x)!==false)){retained.push([i,s,opts]);continue;}
 const x=(ask(i+1)-ask(i))/2;raw[i]=x;raw[i+1]=s-x;
}
for(let t=1;t<=D;t++)R[t]=R[t-1].slice(1).map((v,i)=>Math.abs(v-R[t-1][i]));
if(R.some(r=>r[0]>1)||R[110].some((v,j)=>v>(j%2===1?1:2))||R[128].some(v=>v>1))throw Error("base");
for(const [i,s,opts] of retained){
 if(asked[i+1])throw Error("read");
 for(const x of opts)if(test(i,x,s-x)===false)throw Error([i,x]);
}
return {proposed:proposals.length,retained:retained.length,queried:asked.reduce((s,v)=>s+v,0),bits:retained.reduce((s,v)=>s+Math.log2(v[2].length),0),last:ask(N)};}
const r=replay();
if(r.proposed!==1993||r.retained!==1991||r.queried!==260154||r.last!==3681151||r.bits<=3602)throw Error(JSON.stringify(r));
```
