# Exact mixed anchor and gap budget for the colored Gilbreath wall

[Hardy's anchor-only observer](https://github.com/eliottcassidy2000/math/blob/b881ce5040e62e9ab94b31ab4d3a2137ddd22116/research/hardy-gilbreath-colored-wall-exact-prime-anchor-budget.md) needs 160 additional prime anchors, with prime 3 supplied and the final endpoint optional. [Erdős's directed observer](https://github.com/eliottcassidy2000/math/blob/4396b1fc349fddddd57ba8f8adfad9aa0daa4b3c/research/gilbreath-residue-toll-orientation-gated-bound.md) takes 222 individual half-gap reads. Mixing the two under the same independent source-cap test lowers the **exact optimum to 136 paid reads**. One optimum has **112 prime anchors and 24 individual half-gap reads**. This is an offline certificate given the measured mod-8 interior colors and source cap 36, not a proof of those colors, the cap, or the infinite Gilbreath conjecture.

## Exact block cost

As in Hardy, use the least positive residue m_i, write g_i=m_i+8q_i, and let C_i and B_i be the common-cap and backward-allowance bounds in the q_i coordinate. A position is marked if C_i>B_i. Between two paid anchors (or initial prime 3 and the first paid anchor), exact gap reads reveal selected q_i; subtract them from the block's anchor-derived total. With remaining excess E, an unread q_i has exact possible maximum min(C_i,E). To attain this, put that maximum in slot i and distribute the rest within capacities; the observed block and reads guarantee feasibility. Distinct blocks have independent unknown excess allocations. In the free terminal suffix, each marked gap must instead be read individually.

For a fixed threshold t on *remaining* excess, all marked sites with B_i<t must be read to make it legal. Among the others, to bring E down to t use the largest q_i first. Each read has unit cost, so this is optimal. Any feasible selection either reads all marked gaps, or has t equal to the smallest B_i among the unread marked sites. Therefore testing t=0,1,2,3 and the option of reading all marked sites is exact here. Optional reads can be at slots that were not themselves marked: they can still remove excess budget from a neighboring missing read. No primality or shared-source constraints beyond this independent cap observer are used to claim the lower bound.

Construct a DAG over anchor positions; its i→j cost is the exact block cost plus one for the anchor j. After the last anchor pay one for each marked source left. It suffices to stop the graph at the boundary immediately following the last marked source: any first anchor past that point can be moved back there, retaining the same bound because the block shrinks and its actual unread excess cannot increase. The optimum is a shortest path. For every starting position the four threshold histograms update in constant time per next gap; here q_i≤4. The replay checks 8,370,186 candidate anchored blocks, backtracks the solution, and validates the named gap reads against every block's actual remaining excess.

Three archive lenses: the [marked-reads atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) separates choosing a physical witness from compressing its report; the [guard retiming proof](https://github.com/eliottcassidy2000/math/blob/11c9a2a6922985d9c5ca035abc301aa6203f8e1c/research/gilbreath-quartic-guard-placement-retiming-and-eleven-waiver-profile.md) suggests preserving named intervals, not merely the number of endpoints; and the [Rule 126 transport dual](https://github.com/eliottcassidy2000/math/blob/08f647b5e4265c7e92354986a0688013827e3fec/research/gauss-rule126-transport-feasible-edge-modulus.md) gives the exact shortest-path language but here costs are selected integer queries. The [shared-source examples](https://github.com/eliottcassidy2000/math/blob/ca82b5f898593ac488909fac44bfdb803019b091/research/littlewood-gilbreath-oriented-sibling-source-read-minimum.md) still distinguish this observer from the actual joint fold.

```js
console.log((()=>{
const K=8192,p=[],sieve=new Uint8Array(90000);
for(let n=2;p.length<K+2;n++)if(!sieve[n]){
 p.push(n);for(let j=n*n;j<sieve.length;j+=n)sieve[j]=1;
}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2));
const H=Math.max(...a), ar=a.slice(), rows=[Uint8Array.from(a,x=>x&7)];
for(let t=1;t<K;t++){
 const row=new Uint8Array(K-t);
 for(let i=0;i<K-t;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);row[i]=ar[i]&7;}
 rows.push(row);
}
const inf=30000,A=new Int16Array(K).fill(inf),hist=[0,0,0,0,0];
for(let t=K-1;t>=1;t--){
 const r=rows[t],s=rows[t-1];A[0]=Math.min(A[0],Math.floor((1-r[0])/8));
 let prev=inf;
 for(let i=0;i<r.length;i++){
  const b=A[i], l=s[i],u=s[i+1],c=r[i];
  A[i]=Math.min(prev,((l-u)&7)===c?b+(c+u-l)/8:inf);
  prev=((u-l)&7)===c?b+(c+l-u)/8:inf;
 }
 A[r.length]=prev;
}
for(let i=0;i<K;i++){
 if(Math.floor(a[i]/8)>A[i])throw Error("exact source fails");
 if(Math.floor((H-(a[i]&7))/8)>A[i])hist[A[i]]++;
}
if(p.at(-1)!==84053||H!==36||hist.join()!=="35,117,55,15,0")
 throw Error("wrong directed observer census");
const base=a.map(x=>(x&7)||8), q=a.map((x,i)=>(x-base[i])/8);
const need=a.map((x,i)=>+(Math.floor((H-(x&7))/8)>A[i]));
const allowed=Int16Array.from(A,(b,i)=>b-(base[i]===8?1:0));
const last=need.lastIndexOf(1),M=last+1,pre=Array(M+1).fill(0);for(let i=0;i<M;i++){pre[i+1]=pre[i]+need[i];}
const d=Array(M+1).fill(9999),pa=Array(M+1),mixed=Array(M+1).fill(9999);d[0]=0;mixed[0]=0;
let best=[pre[M],0]; let sweeps=0;
function option(h,mass,nr,t){
 let l=mass-t;if(l<=0)return nr;
 for(let w=4;w>=1;w--){let ct=Math.min(h[w],Math.ceil(l/w));nr+=ct;l-=ct*w;if(l<=0)return nr;}
 throw Error("quota");
}
for(let i=0;i<M;i++){
 const H=Array.from({length:4},()=>[0,0,0,0,0]),mass=[0,0,0,0],forced=[0,0,0,0];
 for(let j=i;j<M;j++){
  let opt=pre[j+1]-pre[i],ot=4;
  for(let t=0;t<4;t++){
   if(need[j]&&allowed[j]<t)forced[t]++;
   else{mass[t]+=q[j];H[t][q[j]]++;}
   const o=option(H[t],mass[t],forced[t],t);if(o<opt){opt=o;ot=t;}
  }
  const val=d[i]+1+opt;
  if(val<d[j+1]||(val===d[j+1]&&mixed[i]+opt<mixed[j+1])){d[j+1]=val;mixed[j+1]=mixed[i]+opt;pa[j+1]=[i,opt,ot];}
  sweeps++;
 }
 const v=d[i]+pre[M]-pre[i];if(v<best[0]||v===best[0]&&mixed[i]+pre[M]-pre[i]<mixed[best[1]]+pre[M]-pre[best[1]])best=[v,i];
}
if(d[M]<best[0]||d[M]===best[0]&&mixed[M]<mixed[best[1]]+pre[M]-pre[best[1]])best=[d[M],M];
let i=best[1], blocks=[];while(i){const [u,m,t]=pa[i];blocks.push([u,i,m,t]);i=u;}
const gaps=[];
for(const [l,r,m,t] of blocks){
 const mandatory=[], spare=[];
 for(let i=l;i<r;i++)(need[i]&&allowed[i]<t?mandatory:spare).push(i);
 const taken=mandatory.slice();
 if(t<4){
   let E=spare.reduce((s,i)=>s+q[i],0);
   spare.sort((i,j)=>q[j]-q[i]||i-j);
   for(let j=0;E>t;j++){const i=spare[j];taken.push(i);E-=q[i];}
 }
 const used=new Set(taken);
 const left=Array.from({length:r-l},(_,j)=>l+j).filter(i=>!used.has(i));
 const E=left.reduce((s,i)=>s+q[i],0);
 if(taken.length!==m||left.some(i=>need[i]&&allowed[i]<E))throw Error("witness");
 gaps.push(...taken);
}
for(let i=best[1];i<M;i++)if(need[i])gaps.push(i);
if(best[0]!==136||blocks.length!==112||gaps.length!==24||best[1]!==4012)throw Error("output");
return {best,M,sweeps,anchors:blocks.length,individual:gaps.length,anchorIndices:blocks.slice().reverse().map(b=>b[1]),gapIndices:gaps.slice().sort((a,b)=>a-b),mixed:blocks.filter(z=>z[2]).slice(0,30)};
})());
```
