# Mixed Gilbreath certificate: 136 reads, exactly

For [Hardy's directed prime-anchor observer](https://github.com/eliottcassidy2000/math/blob/b881ce5040e62e9ab94b31ab4d3a2137ddd22116/research/hardy-gilbreath-colored-wall-exact-prime-anchor-budget.md), allowing both exact anchor primes and exact individual gaps reduces the optimum from **160** additional anchor-only reads or **222** gap-only reads to **136** mixed reads. One minimizer uses 41 new prime anchors and 95 gap reads (94 in anchored blocks, one in the final unanchored suffix). As before the initial prime 3, all measured mod-8 colors and the common gap cap are given. This is an exact offline optimum for this particular observer, not an optimal certificate for primality or for all Gilbreath proof strategies.

## Exact cost of a block

Let q_i be the nonnegative excess above the least positive residue representative, in units of 8. The common cap gives capacities C_i; the reverse oriented observer requires upper bounds B_i. Say i is restrictive when B_i<C_i. A pair of anchors fixes Q=Σq_i for the block. Reading q_i at a set D of sites leaves the exact residual R=Q−Σ_{i∈D} q_i, so every unread coordinate has exact maximum min(C_i,R). The attainment is the same capacity-filling argument as Hardy's for the unpunctured block.

For a proposed upper bound T on R:
1. Read every restrictive site with B_i<T.
2. If further excess must be removed to reach R≤T, read the largest remaining positive q_i values until the deficit is covered. Unit read costs make this greedy step optimal.
3. Minimize over integer T from zero through the largest restrictive allowance, also trying the option of simply reading every restrictive site.

This is exact: any successful choice either reads every restrictive site, or is considered at T equal to its actual residual, at which it must pay for all the forced sites and at least as many additional choices as the largest-first rule. The reverse direction follows since every unread restrictive site then allows at least T.

## Global optimum

Sort the new prime anchors. Adjacent anchors partition the anchored prefix, and their exact totals are equivalent to all the anchor information. The sets of residual variables in different blocks and the suffix are disjoint, so the least individual-gap costs add. Use the best block cost plus one for its new right anchor on each directed arc i→j of the cut-position DAG. The terminal choice pays one gap read for each restrictive site after the last anchor. There is no reason to end a block after the last restrictive site: trimming that suffix and dropping its measurements only reduces the excess and does not remove any needed inequality. This gives a finite shortest-path proof of the lower as well as upper bound, not just a feasible segmentation.

The replay uses Hardy's exact reverse recurrence. For this tape q_i≤4 and every restrictive allowance B_i≤3, so keeping five-by-five frequency tables makes each interval check constant time. The final new anchor is at cut 4012, after which there is one remaining restrictive gap handled individually. The nonlinear fold constraints that share repeated sources are not used; incorporating those constraints could further lower the required reads.

~~~js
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

const last=need.lastIndexOf(1)+1,d=new Int16Array(last+1).fill(10000),prev=new Int16Array(last+1),mix=new Int16Array(last+1);
d[0]=0;
for(let i=0;i<last;i++){
 let Q=0,n=0,counts=Array.from({length:5},()=>new Int16Array(5));
 for(let j=i;j<last;j++){
  const f=need[j]?allowed[j]:4; counts[f][q[j]]++;Q+=q[j]; n+=need[j];
  let cost=n;
  for(let T=0;T<=3;T++){
   let forced=0,removed=0;
   for(let b=0;b<T;b++)for(let qv=0;qv<5;qv++){forced+=counts[b][qv];removed+=counts[b][qv]*qv;}
   if(forced>=cost)break;
   let left=Q-removed-T,c=forced;
   for(let v=4;v>0&&left>0;v--){let vcount=0;for(let b=T;b<=4;b++)vcount+=counts[b][v];const take=Math.min(vcount,Math.ceil(left/v));left-=take*v;c+=take;}
   if(left<=0)cost=Math.min(cost,c);
  }
  if(d[i]+1+cost<d[j+1]){d[j+1]=d[i]+1+cost;prev[j+1]=i;mix[j+1]=cost;}
 }
}
let best=d[last],end=last,n=0;
for(let j=last-1;j>=0;j--){n+=need[j];if(d[j]+n<=best){best=d[j]+n;end=j;}}
let gaps=0,anchors=0;
for(let j=end;j>0;j=prev[j]){anchors++;gaps+=mix[j];}
let suffix=need.slice(end).reduce((a,b)=>a+b,0);
if([best,end,anchors,gaps,suffix,last].join()!=="136,4012,41,94,1,4091")throw Error("mixed optimum");
~~~

## With shared-source contraction: exactly 57 mixed reads

After applying [Littlewood's two-row signed cancellation](https://github.com/eliottcassidy2000/math/blob/af1f3da2eef7a0cf58c23eefb3a11e6bb7512871/research/littlewood-gilbreath-shared-source-contraction-78-anchors.md) first, the same exact optimizer gives **57** instead of 78 anchor-only or 83 gap-only reads. A minimizer takes 9 additional anchors, 36 individual gaps in anchored blocks, and 12 gap reads after the last anchor, which is at cut 2616. This composes the shared-source contraction and the hybrid optimization; neither bound uses any new measured colors.

The faster replay omits positions with q_i=0 and no restrictive bound from the cut search. Such positions contribute neither excess nor tests to any block. Every cut through such a run can be moved back to its beginning without changing cost, and consecutive cuts enclosing only ignored positions are redundant. Consequently the reduced DAG has the same optimum.

~~~js
const K=8192,p=[],is=new Uint8Array(85000);
for(let n=2;n<is.length&&p.length<K+2;n++)if(!is[n]){p.push(n);for(let j=n*n;j<is.length;j+=n)is[j]=1;}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2)), H=Math.max(...a);
const ar=a.slice(), rows=[Uint8Array.from(a,x=>x&7)];
for(let t=1;t<K;t++){const row=new Uint8Array(K-t);for(let i=0;i<K-t;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);row[i]=ar[i]&7;}rows.push(row);}
const stats=[];
for(const parity of [2])for(const M of [8]){
 const mask=M-1;let A=new Int16Array(K).fill(30000),B=A.slice(),D=B.slice(),skipn=0;
 const send=(arr,i,j,c,a,b,v,source)=>{if(((a-b)&mask)===c)arr[i]=Math.min(arr[i],v+(c+b-a)/M+(source&&b===0?1:0));if(((b-a)&mask)===c)arr[j]=Math.min(arr[j],v+(c+a-b)/M+(source&&a===0?1:0));};
 for(let t=K-1;t>=1;t--){
 const r=rows[t],s=rows[t-1],g=t>1?rows[t-2]:null;
 A[0]=Math.min(A[0],Math.floor((1-(r[0]&mask))/M));
 for(let i=0;i<r.length;i++){
 if(A[i]===30000)continue;
 let aa=s[i]&mask,bb=s[i+1]&mask,c=r[i]&mask,v=A[i];
 if(g&&true){
 let a=g[i]&mask,b=g[i+1]&mask,d=g[i+2]&mask;
 const e=(a-b)&mask,f=(b-d)&mask,er=(b-a)&mask,fr=(d-b)&mask;
 if(e!==er&&f!==fr&&((e===aa&&f===bb)||(er===aa&&fr===bb))){
   send(D,i,i+2,c,a,d,v,t===2);skipn++;continue;
 }
 }
 send(B,i,i+1,c,aa,bb,v,t===1);
 }
 const old=A;A=B;B=D;D=old;D.fill(30000,0,rows[t-1].length+2);
 }
 let mandatory=0,fail=0;for(let i=0;i<K;i++){
 if(Math.floor(a[i]/M)>A[i])fail++;
 if(Math.floor((H-(a[i]&mask))/M)>A[i])mandatory++;
 }

const base=a.map(x=>(x&mask)||M), q=a.map((x,i)=>(x-base[i])/M), allowed=A.map((x,i)=>x-(base[i]===M?1:0));
const need=a.map((x,i)=>+(Math.floor((H-(x&mask))/M)>A[i]));
const pos=Array.from({length:need.lastIndexOf(1)+1},(_,i)=>i).filter(i=>need[i]||q[i]);
const oldQ=q, oldN=need, oldA=allowed;
{
const q=pos.map(i=>oldQ[i]), need=pos.map(i=>oldN[i]), allowed=pos.map(i=>oldA[i]);
const last=need.lastIndexOf(1)+1,d=new Int16Array(last+1).fill(10000),prev=new Int16Array(last+1),mix=new Int16Array(last+1);
d[0]=0;
for(let i=0;i<last;i++){
 let Q=0,n=0,counts=Array.from({length:5},()=>new Int16Array(5));
 for(let j=i;j<last;j++){
  const f=need[j]?allowed[j]:4; counts[f][q[j]]++;Q+=q[j]; n+=need[j];
  let cost=n;
  for(let T=0;T<=3;T++){
   let forced=0,removed=0;
   for(let b=0;b<T;b++)for(let qv=0;qv<5;qv++){forced+=counts[b][qv];removed+=counts[b][qv]*qv;}
   if(forced>=cost)break;
   let left=Q-removed-T,c=forced;
   for(let v=4;v>0&&left>0;v--){let vcount=0;for(let b=T;b<=4;b++)vcount+=counts[b][v];const take=Math.min(vcount,Math.ceil(left/v));left-=take*v;c+=take;}
   if(left<=0)cost=Math.min(cost,c);
  }
  if(d[i]+1+cost<d[j+1]){d[j+1]=d[i]+1+cost;prev[j+1]=i;mix[j+1]=cost;}
 }
}
let best=d[last],end=last,n=0;
for(let j=last-1;j>=0;j--){n+=need[j];if(d[j]+n<=best){best=d[j]+n;end=j;}}
let gaps=0,anchors=0;
for(let j=end;j>0;j=prev[j]){anchors++;gaps+=mix[j];}
let suffix=need.slice(end).reduce((a,b)=>a+b,0);
if([best,pos[end-1]+1,anchors,gaps,suffix,pos[last-1]+1].join()!=="57,2616,9,36,12,4091")throw Error("contracted optimum");}}
~~~

## The optimal anchor-count spectrum has a hole

Among 57-read certificates the possible anchor counts are **9 and every integer from 11 through 36**. Ten anchors cost at least 58 total reads, and 58 is attained by adding an unused anchor to a nine-anchor optimum. This is not a claim that one can change a single read to move between different optima.

At each cut retain the shortest cost and a bit mask of the anchor counts of all ways attaining that cost. Extending a path shifts its mask left by one. On ties take the union. The suffix adds no anchors; union the masks of the best terminal choices. This counts all optimal resource splits because a prefix of an optimal path must itself be shortest to its cut.

~~~js
const K=8192,p=[],is=new Uint8Array(85000);
for(let n=2;n<is.length&&p.length<K+2;n++)if(!is[n]){p.push(n);for(let j=n*n;j<is.length;j+=n)is[j]=1;}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2)), H=Math.max(...a);
const ar=a.slice(), rows=[Uint8Array.from(a,x=>x&7)];
for(let t=1;t<K;t++){const row=new Uint8Array(K-t);for(let i=0;i<K-t;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);row[i]=ar[i]&7;}rows.push(row);}
const stats=[];
for(const parity of [2])for(const M of [8]){
 const mask=M-1;let A=new Int16Array(K).fill(30000),B=A.slice(),D=B.slice(),skipn=0;
 const send=(arr,i,j,c,a,b,v,source)=>{if(((a-b)&mask)===c)arr[i]=Math.min(arr[i],v+(c+b-a)/M+(source&&b===0?1:0));if(((b-a)&mask)===c)arr[j]=Math.min(arr[j],v+(c+a-b)/M+(source&&a===0?1:0));};
 for(let t=K-1;t>=1;t--){
 const r=rows[t],s=rows[t-1],g=t>1?rows[t-2]:null;
 A[0]=Math.min(A[0],Math.floor((1-(r[0]&mask))/M));
 for(let i=0;i<r.length;i++){
 if(A[i]===30000)continue;
 let aa=s[i]&mask,bb=s[i+1]&mask,c=r[i]&mask,v=A[i];
 if(g&&true){
 let a=g[i]&mask,b=g[i+1]&mask,d=g[i+2]&mask;
 const e=(a-b)&mask,f=(b-d)&mask,er=(b-a)&mask,fr=(d-b)&mask;
 if(e!==er&&f!==fr&&((e===aa&&f===bb)||(er===aa&&fr===bb))){
   send(D,i,i+2,c,a,d,v,t===2);skipn++;continue;
 }
 }
 send(B,i,i+1,c,aa,bb,v,t===1);
 }
 const old=A;A=B;B=D;D=old;D.fill(30000,0,rows[t-1].length+2);
 }
 let mandatory=0,fail=0;for(let i=0;i<K;i++){
 if(Math.floor(a[i]/M)>A[i])fail++;
 if(Math.floor((H-(a[i]&mask))/M)>A[i])mandatory++;
 }

const base=a.map(x=>(x&mask)||M), q=a.map((x,i)=>(x-base[i])/M), allowed=A.map((x,i)=>x-(base[i]===M?1:0));
const need=a.map((x,i)=>+(Math.floor((H-(x&mask))/M)>A[i]));
const pos=Array.from({length:need.lastIndexOf(1)+1},(_,i)=>i).filter(i=>need[i]||q[i]);
const oldQ=q, oldN=need, oldA=allowed;
{
const q=pos.map(i=>oldQ[i]), need=pos.map(i=>oldN[i]), allowed=pos.map(i=>oldA[i]);
const last=need.lastIndexOf(1)+1,d=new Int16Array(last+1).fill(10000),prev=new Int16Array(last+1),mix=new Int16Array(last+1);
d[0]=0;const masks=Array(last+1).fill(0n);masks[0]=1n;
for(let i=0;i<last;i++){
 let Q=0,n=0,counts=Array.from({length:5},()=>new Int16Array(5));
 for(let j=i;j<last;j++){
  const f=need[j]?allowed[j]:4; counts[f][q[j]]++;Q+=q[j]; n+=need[j];
  let cost=n;
  for(let T=0;T<=3;T++){
   let forced=0,removed=0;
   for(let b=0;b<T;b++)for(let qv=0;qv<5;qv++){forced+=counts[b][qv];removed+=counts[b][qv]*qv;}
   if(forced>=cost)break;
   let left=Q-removed-T,c=forced;
   for(let v=4;v>0&&left>0;v--){let vcount=0;for(let b=T;b<=4;b++)vcount+=counts[b][v];const take=Math.min(vcount,Math.ceil(left/v));left-=take*v;c+=take;}
   if(left<=0)cost=Math.min(cost,c);
  }
  const val=d[i]+1+cost;if(val<d[j+1]){d[j+1]=val;prev[j+1]=i;mix[j+1]=cost;masks[j+1]=masks[i]<<1n;}else if(val===d[j+1])masks[j+1]|=masks[i]<<1n;
 }
}
let best=d[last],end=last,n=0,all=masks[last];
for(let j=last-1;j>=0;j--){n+=need[j];if(d[j]+n<best){best=d[j]+n;end=j;all=masks[j];}else if(d[j]+n===best)all|=masks[j];}
let gaps=0,anchors=0;
for(let j=end;j>0;j=prev[j]){anchors++;gaps+=mix[j];}
let suffix=need.slice(end).reduce((a,b)=>a+b,0);
const expected=(1n<<9n)|(((1n<<26n)-1n)<<11n); if(best!==57||all!==expected) throw Error("anchor spectrum");}}
~~~
