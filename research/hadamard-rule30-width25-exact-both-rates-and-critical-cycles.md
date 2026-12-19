# Exact Rule 30 width-25 gap graph and both sharp rates

For the free-exterior width-25 strip with alternating center, the full reachable gap graph has **23,568 states and 41,501 labeled transitions**. There are 116,997,241 retained state memberships across those reachable subsets. This computes the actual strip language, not a relaxation with selected shorter forbidden factors.

Let K count gaps with exactly three zeros, m count all complete gaps, and L be their duration in zero-phase sample intervals. Then the exact bounds are
    
    16K−3m ≤ 91,      50K−3L ≤ 266.
    
Both finite allowances are attained by seven consecutive size-three gaps: the initial-mark state follows that word to subset index 1010. The limiting optimal gap fraction is **3/16**, and the limiting optimal elapsed fraction is **6/25**, confirming the witnessed bound in [earlier work](https://github.com/eliottcassidy2000/math/blob/ec48fbd5ad8701735e7336205d9db60b31401b88/research/rule30-width25-exact-time-rate-and-gap-refinement.md). There are exactly two critical gap cycles, from subset indices 756 and 5129:
    
    4113411342441413
    1134141113411341
    
Only the latter also maximizes elapsed share. The core consists of the two directed 16-cycles with a shared directed edge; it has 31 distinct labeled edges. In the elapsed criterion its core is one 16-cycle. These are all simple maximizing cycles of the indicated graph, not a claim about actual singleton trajectories.

## Standalone replay

Run with a JS host allowing roughly a gigabyte of memory; most of the time is spent enumerating the full width-25 subset bank. The transitions use the marked two-step recursion with freely chosen exterior bits. Every equality is resolved by full sorted member lists, not fingerprints alone. Integer potential certificates telescope on all intervals; their tight cycles give the lower bounds by repetition.

```js
function graph(w,cap=100000,mem=85000000){
 const N=1<<w,M=N-1,top=1<<(w-1),F=(s,c,e)=>(((s<<1)|c)^(s|((s>>1)|e)))&M;
 const marks=new Uint16Array(N),buf=new Uint32Array(N);let stamp=0;
 function step(S,b){
  if(++stamp===65536){marks.fill(0);stamp=1;}
  let n=0, count=S?.length??N/2;
  for(let i=0;i<count;i++){
   const s=S?S[i]:2*i+1;if((s&1)!==b)continue;
   const x=F(s,0,0),y=F(s,0,top),u=F(x,1,0),v=F(x,1,top),p=F(y,1,0),q=F(y,1,top);
   if(marks[u]!==stamp){marks[u]=stamp;buf[n++]=u;}
   if(marks[v]!==stamp){marks[v]=stamp;buf[n++]=v;}
   if(marks[p]!==stamp){marks[p]=stamp;buf[n++]=p;}
   if(marks[q]!==stamp){marks[q]=stamp;buf[n++]=q;}
  }
  return buf.slice(0,n);
 }
 function key(S){let a=0,b=0;for(let i=0;i<S.length;i++){a=(a+Math.imul(S[i]+1,2654435761^(i<<4)))|0;b=Math.imul(31,b)^S[i];}return S.length+":"+a+":"+b;}
 const root=step(null,1).sort(),Q=[root],seen=new Map([[key(root),[0]]]),E=[];
 let size=root.length;
 for(let i=0;i<Q.length;i++){
  let S=Q[i];E[i]=[];
  for(let gap=1;gap<=4;gap++){
   S=step(S,0);const R=step(S,1).sort();if(!R.length){E[i].push(-1);continue;}
   const k=key(R),a=seen.get(k)??[];let z=a.find(u=>R.every((v,j)=>v===Q[u][j]));
   if(z===undefined){z=Q.length;Q.push(R);a.push(z);seen.set(k,a);size+=R.length;}
   if(Q.length>cap||size>mem)throw Error(JSON.stringify({sat:true,w,i,size,n:Q.length}));
   E[i].push(z);
  }
 }
 return {E,size};
}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function audit(E,p,q,time){
 const n=E.length,P=new Int32Array(n),par=new Int32Array(n).fill(-1),gpar=new Uint8Array(n);
 const weight=g=>q*(g===3)-p*(time?1+g:1);
 let stable=false,updates=0;
 for(let it=0;it<n;it++){
  let v=-1;
  for(let a=0;a<n;a++)for(let g=1;g<5;g++){
   const b=E[a][g-1];if(b>=0&&P[b]<P[a]+weight(g)){P[b]=P[a]+weight(g);par[b]=a;gpar[b]=g;v=b;updates++;}
  }
  if(v<0){stable=true;break;}
  if(it>=100&&it%25===0){
   let u=v;const seen=new Map(),w=[];
   while(u>=0&&!seen.has(u)){seen.set(u,w.length);w.push(gpar[u]);u=par[u];}
   if(u>=0){const y=w.slice(seen.get(u)).reverse();if(y.reduce((s,g)=>s+weight(g),0)>0)return {better:y};}
  }
 }
 if(!stable)throw Error("nonconvergent, no cycle extracted");
 const I=E.map(()=>0),O=E.map(()=>0);
 const T=E.flatMap((row,a)=>row.flatMap((b,i)=>{
  if(b<0||P[b]!==P[a]+weight(i+1))return [];
  I[b]++;O[a]++;return [[a,b,i+1]];
 }));
 const A=E.map(()=>[]),B=E.map(()=>[]);for(const [a,b,g] of T){A[a].push(b);B[b].push(a);}
 const Q=[];for(let i=0;i<n;i++)if(!I[i]||!O[i])Q.push(i);
 const killed=new Uint8Array(n);for(let j=0;j<Q.length;j++){
  const x=Q[j];if(killed[x])continue;killed[x]=1;
  for(const t of A[x])if(--I[t]===0)Q.push(t);
  for(const t of B[x])if(--O[t]===0)Q.push(t);
 }
 const S=T.filter(([a,b])=>!killed[a]&&!killed[b]);
 let wit="";
 if(S.length){
  const links=new Map();for(const [a,b,g] of S)links.set(a,[b,g]);
  let u=S[0][0],w=[],seen=new Map();
  while(!seen.has(u)){seen.set(u,w.length);const [v,g]=links.get(u);w.push(g);u=v;}
  wit=w.slice(seen.get(u)).join("");
 }
 return {p,q,time,peak:P.reduce((a,b)=>Math.max(a,b)),tight:S.length,wit,updates,edges:S};
}

const {E,size}=graph(25,50000,125000000);
if(E.length!==23568||size!==116997241||E.flat().filter(z=>z>=0).length!==41501)throw Error("graph");
const g=audit(E,3,16,0),t=audit(E,3,50,1);
if(g.peak!==91||t.peak!==266||g.tight!==31||t.tight!==16)throw Error("potentials");
function walk(i,s){for(const g of s)i=E[i][+g-1];return i}
if(walk(0,"3333333")!==1010||walk(756,"4113411342441413")!==756||walk(5129,"1134141113411341")!==5129)throw Error("witness");
function simple(R){
 const D=new Map();for(const [a,b,g] of R.edges){if(!D.has(a))D.set(a,[]);D.get(a).push([b,g]);}
 const cycles=[];for(const a of D.keys()){
  function visit(u,used,w){for(const [b,g] of D.get(u)??[]){if(b===a)cycles.push([a,w+g]);else if(b>a&&!used.has(b)){used.add(b);visit(b,used,w+g);used.delete(b);}}}
  visit(a,new Set([a]),"");
 }
 return cycles.sort((a,b)=>a[0]-b[0]);
}
if(JSON.stringify(simple(g))!=='[[756,"4113411342441413"],[5129,"1134141113411341"]]'||JSON.stringify(simple(t))!=='[[5129,"1134141113411341"]]')throw Error("critical cycles");
```
