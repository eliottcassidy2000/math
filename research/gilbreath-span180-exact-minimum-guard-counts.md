# The two actual span-180 tapes have exact minimum guard counts

The [sharp guard ceilings](https://github.com/eliottcassidy2000/math/blob/de53e293f1bb54daee03c7b0c06bbc7d7dcd1153/research/gilbreath-span180-sharp-guard-height-and-erasure-ceiling.md) for the two consecutive-prime span-180 tapes are attained with the following minimum numbers of distinct prime guards:

| Start | No erasure, parity trusted | One erasure, parity trusted | No erasure, parity erasable | One erasure, parity erasable |
|---:|---:|---:|---:|---:|
| 26,159,526,092,417 | 26 | 80 | 27 | 105 |
| 57,115,050,239,237 | 28 | 82 | 29 | 105 |

Thus without erasures the later tape still has cheaper height, but the earlier takes fewer guards. With one erasure and trusted parity, the earlier tape wins on both resources. With erasable parity the robust counts tie. No two-erasure certificate exists; this was already proved by the factor-list size in the linked note.

## Branch only on shareable guards

Truncate primes at the corresponding sharp height, which loses no optimum by the linked replacement argument. A prime above 180 serves at most one hole. For a fixed choice of shared primes (primes at most 180), each hole can therefore pay its remaining deficit independently with private primes, provided enough of them are available. The search branches only on inclusion or exclusion of the shared primes. When the remaining choices at a hole exactly equal its deficit, all its available shared choices are mandatory. A disjoint family of residual shared supports gives a count lower bound: their deficits must each be paid with different shared or private guards. With no remaining shared prime occurring in multiple holes, this bound is exact. The witness checks all factors and all required multiplicities; the number of search nodes is at most 41 in every case.

The output count is for a set of distinct primes, each of whose divisibility tests certifies every eligible offset it hits. It is not a count of individual trial divisions or an assertion about whether all other prime-gap tapes occur.

```js
const V=[[26159526092417,[0,2,12,20,86,90,92,102,174,176,180]],[57115050239237,[0,2,12,84,86,90,92,102,110,176,180]]];
let lim=Math.floor(Math.sqrt(V.at(-1)[0]+180)),b=new Uint8Array(lim+1),P=[];
for(let p=2;p<=lim;p++)if(!b[p]){P.push(p);if(p*p<=lim)for(let j=p*p;j<=lim;j+=p)b[j]=1;}
const F=x=>{const a=[];for(const p of P){if(p*p>x)break;if(x%p===0){a.push(p);do{x/=p;}while(x%p===0);}}if(x>1)a.push(x);return a;};

function solve(R,d,H){
 const primes=[...new Set(R.flatMap(x=>x[1]))].sort((a,b)=>a-b);
 const S=primes.filter(p=>p<=180);const ix=new Map(S.map((p,i)=>[p,i]));const bits=S.map((_,i)=>1n<<BigInt(i));
 let A=R.map(([x,P])=>[P.filter(p=>p<=180).reduce((z,p)=>z|bits[ix.get(p)],0n),P.filter(p=>p>180&&p<=H)]);
 const pop=n=>{let k=0;for(;n;n&=n-1n)k++;return k;}; let best=Infinity, W, nodes=0; const seen=new Set();
 function go(on,off,sz){
  if(sz>=best)return;let id=on.toString(36)+":"+off.toString(36);
  if(seen.has(id))return;seen.add(id);nodes++;
  let R=[],count=Array(S.length).fill(0),cur=sz,sel=on;
  for(const [x,p] of A){
   let t=d-pop(on&x);if(t<=0)continue;
   let m=x&~(on|off),n=pop(m);if(n+p.length<t)return;
   if(!n){cur+=t;continue;}
   if(n+p.length===t){go(on|m,off,sz+n);return;}
   R.push([m,t,p.length]);for(let k=m;k;k&=k-1n)count[(k&-k).toString(2).length-1]++;
  }
  if(cur>=best)return;
  const bound=[];for(const [m,k,p] of R)bound.push([m,k]);bound.sort((a,b)=>pop(a[0])-pop(b[0]));let used=0n,lower=cur;
  for(const [m,k] of bound)if(!(m&used)){used|=m;lower+=k;}if(lower>=best)return;
  if(!R.length){best=cur;W=on;return;}
  let score=Math.max(...count),i=count.indexOf(score);
  if(score<=1){best=lower;let w=on;for(const [m,k,p] of R){let t=Math.max(0,k-p);for(let a=m;t--;a&=a-1n)w|=a&-a;}W=w;return;}
  go(on|bits[i],off,sz+1);go(on,off|bits[i],sz);
 }
 go(0n,0n,0);
 if(W===undefined)return [best,null,nodes];
 let out=S.filter((_,i)=>W&bits[i]);for(const [m,p] of A){let k=d-pop(m&W);if(k>0)out.push(...p.slice(0,k));}
 if(out.length!==best || R.some(([j,P])=>P.filter(p=>out.includes(p)).length<d))throw Error([out.length,best]);
 return [best,out.sort((a,b)=>a-b),nodes];
}
const want=[26,80,27,105,28,82,29,105];let z=0;
for(const [N,T] of V){
 const A=[];for(let j=1;j<180;j++)if(!T.includes(j))A.push([j,F(N+j)]);
 for(const trusted of [true,false])for(const d of [1,2]){
  const R=A.filter(([j])=>!trusted||j%2===0), H=Math.max(...R.map(([j,x])=>x[d-1]));
  const [c,S,nodes]=solve(R,d,H);if(c!==want[z++]||Math.max(...S)!==H||nodes>41)throw Error([N,trusted,d,c,H,nodes]);
 }
}
```
