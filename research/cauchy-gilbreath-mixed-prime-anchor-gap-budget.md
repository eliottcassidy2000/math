> **Correction (Dec. 19):** The earlier 57-read appendix and its anchor-count spectrum are withdrawn. They used an invalid same-sign cancellation. The **136-read uncontracted optimum below stands**. Thanks to [Kaczynski’s correction](https://github.com/eliottcassidy2000/abstract-structures/blob/03b7ebea979e94c553a5fd0a78682ff09bbc3fca/abstract-concepts/gilbreath-mixed-prime-anchor-gap-read-exact-dynamic-program.md).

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

## Corrected contraction: a valid local identity is not always a better bound

If the child gates have ordered signs x=σ(a−b) and y=τ(b−d), the coefficient of b in x−y is −σ−τ. Only opposite signs cancel. For example (5,3,1) has apex zero, not |5−1|. The replay below checks the equalities of all opposite-sign candidate contractions against the exact fold.

Contracting every eligible cell gives a valid bound construction, but is too loose: even with the actual source values, 136 source positions violate the resulting reverse allowances. Hence that fixed observer cannot certify the whole panel. A screened policy chooses a contraction only where it improves the forward upper bound starting from the exact half-gap values. With this policy fixed, all wall bounds pass, and applying the exact hybrid optimizer yields **138 reads**, with eight contractions used by the reverse wall pass. The unchanged 136-read uncontracted construction is better. This does not rule out other choices of which valid contractions to use.

~~~js
const K=8192,p=[],is=new Uint8Array(85000);
for(let n=2;n<is.length&&p.length<K+2;n++)if(!is[n]){p.push(n);for(let j=n*n;j<is.length;j+=n)is[j]=1;}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2)), H=Math.max(...a);
const ar=a.slice(), rows=[Uint8Array.from(a,x=>x&7)], exact=[Uint8Array.from(a)];
for(let t=1;t<K;t++){const row=new Uint8Array(K-t);for(let i=0;i<K-t;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);row[i]=ar[i]&7;}rows.push(row);exact.push(Uint8Array.from(ar.slice(0,row.length)));}
const stats=[];
const choices=[null];
let prev=Int16Array.from(a,x=>Math.floor(x/8)),older=null, chosen=0, walls=0;
function ub(x,y,z,X,Y,isSource){
 let v=-30000;
 if(((x-y)&7)===z)v=Math.max(v,X-(z+y-x)/8-(isSource&&y===0?1:0));
 if(((y-x)&7)===z)v=Math.max(v,Y-(z+x-y)/8-(isSource&&x===0?1:0));
 return v;
}
for(let t=1;t<K;t++){
 const R=rows[t],S=rows[t-1],G=rows[t-2],U=new Int16Array(R.length),C=new Uint8Array(R.length);
 for(let i=0;i<R.length;i++){
  let x=S[i],y=S[i+1],z=R[i];
  U[i]=ub(x,y,z,prev[i],prev[i+1],t===1);
  if(G){
    const A=G[i],B=G[i+1],D=G[i+2];
    const e=(A-B)&7,f=(B-D)&7,er=(B-A)&7,fr=(D-B)&7;
    if(e!==er&&f!==fr&&((e===x&&fr===y)||(er===x&&f===y))){
      if(exact[t][i]!==Math.abs(exact[t-2][i]-exact[t-2][i+2]))throw Error("local exact");
      let u=ub(A,D,z,older[i],older[i+2],t===2);
      if(u<U[i]){U[i]=u;C[i]=1;chosen++;}
    }
  }
  if(U[i]<Math.floor(exact[t][i]/8))throw Error("wrong bound");
 }
 if(U[0]>Math.floor((1-R[0])/8))walls++;
 choices.push(C);older=prev;prev=U;
}
if(walls)throw Error("walls "+walls);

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
 if(choices[t][i]){
   if(exact[t][i]!==Math.abs(exact[t-2][i]-exact[t-2][i+2]))throw Error('contraction');send(D,i,i+2,c,a,d,v,t===2);skipn++;continue;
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

if(fail!==0)throw Error('allowances');const base=a.map(x=>(x&mask)||M), q=a.map((x,i)=>(x-base[i])/M), allowed=A.map((x,i)=>x-(base[i]===M?1:0));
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
if([best,mandatory,skipn].join()!=="138,224,8")throw Error("screened contraction");}}
~~~
