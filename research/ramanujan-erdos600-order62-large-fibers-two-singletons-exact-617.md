# Two singleton fibers and a large fiber: exact 617 edges on the order-62 page lift

In the same cap-two Schläfli construction for [Erdős #600](https://www.erdosproblems.com/600), impose exactly two singleton fibers, no empties, total order 62, and some fiber of size at least six. The sharp maximum is **617 edges**. There are **142 singly covered and 475 doubly covered edges** in the maximizing witness. The [one-depleted-line caps 623 and 596](https://github.com/eliottcassidy2000/math/blob/296c41e159c6ba1c87a3d6e136d1a719a9b32de9/research/erdos600-order62-large-fibers-one-depletion-exact-623-596.md) remain separately scoped. This does not bound unrestricted cap-two graphs or close every size profile on this host.

## How the three named lines enter

Fix one largest fiber of size b at line 0. The two depleted lines and the largest line form an ordered triple. The checked automorphisms give the following orbit representatives (listed as the two depleted positions, keeping the largest at 0): (1,2), (1,6), (1,7), (1,8), (7,1), (7,2), (7,8), (7,12). The sizes are respectively 4320, 2160, 2160, 2160, 2160, 2160, 2160, 270 and sum to 27·26·25. Keeping both orders of the two equal singleton fibers is harmless. This is the joint mark absent from a one-depletion calculation. It is analogous to [older 969-edge lift sphere checks](https://github.com/eliottcassidy2000/abstract-structures/blob/c14b3790cc4c3aa687e55ec82cc9ddf1aad98ce1/abstract-concepts/schlafli-81-unequal-fiber-exact-969.md), which keep where the named fibers meet a page, not only the fiber-size histogram.

On the remaining 24 lines start from size two and distribute 12−b increments, never exceeding b on a line. The page scores then sum independently. The witness in the double-six indexing has size six at 0, singleton lines 1 and 6, and size-three lines 2,7,9,10,13,24. Every other line has size two. Its local page histogram is 4·236, 226, 112, 5·122, 2·123, 133, 6·233, 10·223, 15·222. The 233 page score is **18**: put all six edges on the 2×3 board and use the three distinct pairs of columns as the links of the remaining three vertices. The check below replays the resulting graph rather than trusting the sum.

## A cheap upper bound avoids the difficult local pages

For a positive tripartite page with sizes a,b,c let x,y,z be its edge counts on AB, AC, BC. Its triangle count T satisfies
```text
max(x,y,z,cx+by+az−2abc) ≤ T ≤ 2 min(x,y,z).
```
The first three lower bounds come from coverage, and the fourth is the union bound for missing pairs in the full set of abc triples. The upper bounds come from the cap. Maximizing x+y+z over the permitted integer counts gives a safe local value where exact enumeration is not needed. Empty pages are zero; with a singleton, the exact score is min(3b+c,5b) for b≤c here. This little local triangle-budget test is distinct from the global book-size function in [Fox–Loh](https://arxiv.org/abs/1106.0290): it is useful precisely because every edge here has a unique host page.

The code caches known page values and uses induced-link enumeration on the small boards. It uses the three-count upper bound for the rest after caching a few exact larger values. The global upper certificate equals a profile using exact pages only, and replay of its edges gives the stated coverage. The table itself does not need to be exact everywhere.

## Replay

Run both blocks in the same scope (standalone Node.js if concatenated).
```js

function local(a,b,c){
 const P=1<<b,Q=1<<a, pop=Array.from({length:1<<Math.max(a,b)},(_,i)=>i?0:0);for(let k=1;k<pop.length;k++)pop[k]=pop[k>>1]+(k&1);
 const col=[];function perm(a,mask){if(a.length===b){col.push(a);return;}for(let i=0;i<b;i++)if(!(mask>>i&1))perm([...a,i],mask|1<<i);}perm([],0);
 const maps=col.map(pi=>Array.from({length:P},(_,r)=>pi.reduce((a,i,j)=>a+((r>>i&1)<<j),0)));
 const key=A=>A.reduce((x,y)=>x*P+y,0);let best=0,W=null,boards=0,forks=0;
 const row=[];
 function board(){
  const e=row.reduce((z,x)=>z+pop[x],0);if(!e||e+Math.min(c*(a+b),4*e)<=best)return;
  const A=key(row);for(const h of maps)if(key(row.map(x=>h[x]).sort((x,y)=>x-y))<A)return;
  boards++;
  let all=row.reduce((x,y,i)=>x|(y<<(b*i)),0),L=[];
  for(let x=1;x<Q;x++)for(let y=1;y<P;y++){
   let edges=0, once=0, twice=0,ok=true;
   for(let i=0;i<a;i++)if(x>>i&1){
    let z=row[i]&y;if(pop[z]<1||pop[z]>2||twice&z){ok=false;break;}
    edges|=z<<(i*b);twice|=once&z;once|=z;
   }
   if(ok&&once===y)L.push([pop[x]+pop[y],edges,x,y]);
  }
  if(!L.length)return;
  L.sort((x,y)=>y[0]-x[0]);
  let suf=new Int32Array(L.length+1);for(let i=L.length-1;i>=0;i--)suf[i]=suf[i+1]|L[i][1];
  const seq=[];
  function rec(i,k,s,U,V){
   forks++;
   if((all&~(U|suf[i]))!==0)return;
   if(U===all&&e+s>best){best=e+s;W={row:[...row],seq:seq.map(i=>L[i].slice(2))};}
   if(!k)return;
   for(let j=i;j<L.length;j++){
    const [d,B]=L[j];if(e+s+k*d<=best)break;
    if(V&B)continue;
    seq.push(j);rec(j,k-1,s+d,U|B,V|(U&B));seq.pop();
   }
  }
  rec(0,c,0,0,0);
 }
 function go(i,n){
  if(i===a){board();return;}
  for(let j=n;j<P;j++){row.push(j);go(i+1,j);row.pop();}
 }
 go(0,0);return {a,b,c,best,W,boards,forks};
}
function schlafli(){
 const pairs=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pairs.push([i,j]);
 function edge(i,j){if(i>j)[i,j]=[j,i];if(j<12)return i<6&&j>=6&&i!==j-6;
  if(i<12)return pairs[j-12].includes(i%6);
  return pairs[i-12].every(x=>!pairs[j-12].includes(x));
 }
 const tri=[];for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)if(edge(i,j))for(let k=j+1;k<27;k++)if(edge(i,k)&&edge(j,k))tri.push([i,j,k]);
 return {tri,edge};
}

const {tri,edge}=schlafli();
const map0=[17,13,12,3,4,5,6,7,8,26,25,24,2,1,14,15,16,0,18,19,20,21,22,23,11,10,9];
const pairs=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pairs.push([i,j]);
const swap=(a,b)=>Array.from({length:27},(_,v)=>{
 const f=x=>x===a?b:x===b?a:x;
 if(v<12)return Math.floor(v/6)*6+f(v%6);
 let [i,j]=pairs[v-12].map(f).sort((i,j)=>i-j);
 return 12+pairs.findIndex(([x,y])=>i===x&&j===y);
});
const sw6=Array.from({length:27},(_,i)=>i<12?(i+6)%12:i);
const gens=[map0,sw6,...Array.from({length:5},(_,i)=>swap(i,i+1))];
const orbit=(a,b)=>{const q=[[a,b]], seen=new Set([27*a+b]);for(let i=0;i<q.length;i++)for(const g of gens){const [x,y]=q[i].map(i=>g[i]),n=27*x+y;if(!seen.has(n)){seen.add(n);q.push([x,y]);}}return q;};
const reps=[1,7];for(const [b,n] of [[1,432],[7,270]])if(orbit(0,b).length!==n)throw Error("orbits");
const old={"446":43,"356":42,"456":50,"357":44,"366":48,"447":45,"466":56,"556":57,"222":12,"223":14,"224":16,"225":17,"233":18,"234":20,"235":22,"244":24,"245":26,"255":30,"333":21,"334":25,"335":28,"344":30,"345":32,"355":37,"444":36,"445":38,"455":44,"555":51};
const T=16, sc=new Int16Array(T**3), ex=new Uint8Array(T**3);
const key=(a,b,c)=>a*T*T+b*T+c;
function prep(){
 for(let a=0;a<=12;a++)for(let b=a;b<=12;b++)for(let c=b;c<=12;c++){
  let exact=1,x=0;
  if(!a)x=0;else if(a===1)x=Math.min(3*b+c,5*b);
  else if(old[""+a+b+c]!=null&&c<10)x=old[""+a+b+c];
  else if((a-2)+(b-2)+(c-2)>11)continue;
  else if(a*b<=12)x=local(a,b,c).best;
  else {exact=0;x=0;for(let e=0;e<=a*b;e++)for(let f=0;f<=a*c;f++)for(let g=0;g<=b*c;g++)if(Math.max(e,f,g,c*e+b*f+a*g-2*a*b*c)<=2*Math.min(e,f,g))x=Math.max(x,e+f+g);}
  for(const [i,j,k] of [[a,b,c],[a,c,b],[b,a,c],[b,c,a],[c,a,b],[c,b,a]]){sc[key(i,j,k)]=x;ex[key(i,j,k)]=exact;}
 }
}
const inc=Array.from({length:27},(_,i)=>tri.filter(t=>t.includes(i)).map(t=>t.filter(x=>x!==i)));

for(const g of gens)for(let i=0;i<27;i++)for(let j=0;j<27;j++)if(edge(i,j)!==edge(g[i],g[j]))throw Error("automorphism");
const cfg=[]; const set=new Set();
for(let z=1;z<27;z++)for(let w=1;w<27;w++)if(w!==z){
 const enc=(a,b,c)=>(27*a+b)*27+c;
 if(set.has(enc(0,z,w)))continue;
 const q=[[0,z,w]];set.add(enc(0,z,w));
 for(let i=0;i<q.length;i++)for(const g of gens){const [a,b,c]=q[i].map(j=>g[j]),n=enc(a,b,c);
  if(!set.has(n)){set.add(n);q.push([a,b,c]);}
 }
 cfg.push([z,w,q.length]);
}
function run(dp,dq){
 let gbest=0, gex=0,wit=null,witex=null;let rows=[];
 for(let B=6;B<=14-dp-dq;B++)for(const [z,w] of cfg){
  let v=Array(27).fill(2);v[0]=B;v[z]=dp;v[w]=dq;
  const list=Array.from({length:26},(_,i)=>i+1).filter(i=>i!==z&&i!==w);
  let sum=tri.reduce((s,[i,j,k])=>s+sc[key(v[i],v[j],v[k])],0);
  let uncertain=tri.reduce((s,[i,j,k])=>s+1-ex[key(v[i],v[j],v[k])],0);
  let best=-1,bex=-1,why=null,whyex=null,type={};
  function dfs(at,left){
   if(!left){if(sum>best){best=sum;why=v.slice();}if(!uncertain&&sum>bex){bex=sum;whyex=v.slice();}
    if(uncertain&&sum>=600){const s=tri.map(t=>t.map(x=>v[x]).sort((x,y)=>x-y)).filter(([a,b,c])=>!ex[key(a,b,c)]).map(x=>x.join(",")).sort().join(";");type[s]=Math.max(type[s]||0,sum);}
    return;
   }
   for(let u=at;u<list.length;u++){
    const i=list[u];const nb=inc[i].map(([j,k])=>v[j]*T+v[k]);
    for(let q=1;q<=Math.min(B-2,left);q++){
     let d=0,e=0;for(const x of nb){d+=sc[(2+q)*T*T+x]-sc[2*T*T+x];e+=ex[2*T*T+x]-ex[(2+q)*T*T+x];}
     v[i]=2+q;sum+=d;uncertain+=e;dfs(u+1,left-q);v[i]=2;sum-=d;uncertain-=e;
    }
   }
  }
  dfs(0,14-B-dp-dq);if(best>gbest){gbest=best;wit=why;}if(bex>gex){gex=bex;witex=whyex;}rows.push({B,z,w,best,bex,type});
 }
 return {dp,dq,gbest,gex,wit,witex,rows};
}
prep();const out=run(1,1);if(set.size!==27*26*25||out.gbest!==617||out.gex!==617)throw Error("global certificate");console.log(cfg,out.gbest,out.witex);

```

```js
const verify=()=>{
const P=new Map;
const sz=[6,1,3,2,2,2,1,3,2,3,3,2,2,3,2,2,2,2,2,2,2,2,2,2,3,2,2],A=Array.from({length:62},()=>new Uint8Array(62));let n=0;const ix=sz.map(k=>{let i=n;n+=k;return i;});

function add(i,j){if(A[i][j])throw Error("duplicate");A[i][j]=A[j][i]=1;}
let hist={};
for(const t of tri){
 let [u,v,w]=t.slice().sort((x,y)=>sz[x]-sz[y]),a=sz[u],b=sz[v],c=sz[w];let k=[a,b,c].join(",");hist[k]=(hist[k]||0)+1;
 if(a===0)continue;if(!P.has(k))P.set(k,local(a,b,c));const {W}=P.get(k);
 for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(W.row[i]>>j&1)add(ix[u]+i,ix[v]+j);
 for(let h=0;h<W.seq.length;h++){const[x,y]=W.seq[h];for(let i=0;i<a;i++)if(x>>i&1)add(ix[u]+i,ix[w]+h);for(let j=0;j<b;j++)if(y>>j&1)add(ix[v]+j,ix[w]+h);}
}
let counts=[0,0,0];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i][j]){let t=0;for(let k=0;k<n;k++)t+=A[i][k]&A[j][k];if(t<1||t>2)throw Error("cap");counts[t]++;}
if(n!==62||counts[1]+counts[2]!==617)throw Error("order/edges");
if(counts.join()!=="0,142,475")throw Error("coverage"); console.log(n,counts);
};
verify();
```

## Addendum: all exactly-two-depleted cases, including empty lines

Allow both depleted lines to be empty or both singletons or one of each. All remaining lines must still have size ≥2 and a largest fiber has size ≥6. The full table of sharp maxima is

| Depleted fibers | Maximum | Singly covered | Doubly covered |
|---|---:|---:|---:|
| 1 and 1 | 617 | 142 | 475 |
| 0 and 1 | 594 | 108 | 486 |
| 0 and 0 | 576 | 84 | 492 |

The same eight ordered-triple orbits apply, now retaining which depleted position is the empty one. For sizes s,t and largest b, allocate 14−b−s−t increments after putting two vertices on the other 24 lines. This adjusts both the highest possible b and the collection of local page types. Mixed and double-empty witnesses below have size six at line 0.

```text
6,1,3,2,2,2,1,3,2,3,3,2,2,3,2,2,2,2,2,2,2,2,2,2,3,2,2
6,0,2,2,2,2,1,2,3,2,2,2,3,2,3,3,2,2,2,2,2,3,3,3,2,2,2
6,0,2,2,2,2,0,2,3,3,3,2,3,2,2,2,3,2,2,2,2,3,3,2,3,2,2
```

The same triangle-count upper bound proves all three ceilings without exactly solving every page type. In each case a maximizing profile uses exact pages only, and replaying its graph checks every edge. To reproduce this extended scan, use the following **standalone** block instead of the one above; then feed each printed size vector to the same graph-check function (adjust the expected total and coverage per row).

```js

function local(a,b,c){
 const P=1<<b,Q=1<<a, pop=Array.from({length:1<<Math.max(a,b)},(_,i)=>i?0:0);for(let k=1;k<pop.length;k++)pop[k]=pop[k>>1]+(k&1);
 const col=[];function perm(a,mask){if(a.length===b){col.push(a);return;}for(let i=0;i<b;i++)if(!(mask>>i&1))perm([...a,i],mask|1<<i);}perm([],0);
 const maps=col.map(pi=>Array.from({length:P},(_,r)=>pi.reduce((a,i,j)=>a+((r>>i&1)<<j),0)));
 const key=A=>A.reduce((x,y)=>x*P+y,0);let best=0,W=null,boards=0,forks=0;
 const row=[];
 function board(){
  const e=row.reduce((z,x)=>z+pop[x],0);if(!e||e+Math.min(c*(a+b),4*e)<=best)return;
  const A=key(row);for(const h of maps)if(key(row.map(x=>h[x]).sort((x,y)=>x-y))<A)return;
  boards++;
  let all=row.reduce((x,y,i)=>x|(y<<(b*i)),0),L=[];
  for(let x=1;x<Q;x++)for(let y=1;y<P;y++){
   let edges=0, once=0, twice=0,ok=true;
   for(let i=0;i<a;i++)if(x>>i&1){
    let z=row[i]&y;if(pop[z]<1||pop[z]>2||twice&z){ok=false;break;}
    edges|=z<<(i*b);twice|=once&z;once|=z;
   }
   if(ok&&once===y)L.push([pop[x]+pop[y],edges,x,y]);
  }
  if(!L.length)return;
  L.sort((x,y)=>y[0]-x[0]);
  let suf=new Int32Array(L.length+1);for(let i=L.length-1;i>=0;i--)suf[i]=suf[i+1]|L[i][1];
  const seq=[];
  function rec(i,k,s,U,V){
   forks++;
   if((all&~(U|suf[i]))!==0)return;
   if(U===all&&e+s>best){best=e+s;W={row:[...row],seq:seq.map(i=>L[i].slice(2))};}
   if(!k)return;
   for(let j=i;j<L.length;j++){
    const [d,B]=L[j];if(e+s+k*d<=best)break;
    if(V&B)continue;
    seq.push(j);rec(j,k-1,s+d,U|B,V|(U&B));seq.pop();
   }
  }
  rec(0,c,0,0,0);
 }
 function go(i,n){
  if(i===a){board();return;}
  for(let j=n;j<P;j++){row.push(j);go(i+1,j);row.pop();}
 }
 go(0,0);return {a,b,c,best,W,boards,forks};
}
function schlafli(){
 const pairs=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pairs.push([i,j]);
 function edge(i,j){if(i>j)[i,j]=[j,i];if(j<12)return i<6&&j>=6&&i!==j-6;
  if(i<12)return pairs[j-12].includes(i%6);
  return pairs[i-12].every(x=>!pairs[j-12].includes(x));
 }
 const tri=[];for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)if(edge(i,j))for(let k=j+1;k<27;k++)if(edge(i,k)&&edge(j,k))tri.push([i,j,k]);
 return {tri,edge};
}

const {tri,edge}=schlafli();
const map0=[17,13,12,3,4,5,6,7,8,26,25,24,2,1,14,15,16,0,18,19,20,21,22,23,11,10,9];
const pairs=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pairs.push([i,j]);
const swap=(a,b)=>Array.from({length:27},(_,v)=>{
 const f=x=>x===a?b:x===b?a:x;
 if(v<12)return Math.floor(v/6)*6+f(v%6);
 let [i,j]=pairs[v-12].map(f).sort((i,j)=>i-j);
 return 12+pairs.findIndex(([x,y])=>i===x&&j===y);
});
const sw6=Array.from({length:27},(_,i)=>i<12?(i+6)%12:i);
const gens=[map0,sw6,...Array.from({length:5},(_,i)=>swap(i,i+1))];
const orbit=(a,b)=>{const q=[[a,b]], seen=new Set([27*a+b]);for(let i=0;i<q.length;i++)for(const g of gens){const [x,y]=q[i].map(i=>g[i]),n=27*x+y;if(!seen.has(n)){seen.add(n);q.push([x,y]);}}return q;};
const reps=[1,7];for(const [b,n] of [[1,432],[7,270]])if(orbit(0,b).length!==n)throw Error("orbits");
const old={"446":43,"356":42,"456":50,"222":12,"223":14,"224":16,"225":17,"233":18,"234":20,"235":22,"244":24,"245":26,"255":30,"333":21,"334":25,"335":28,"344":30,"345":32,"355":37,"444":36,"445":38,"455":44,"555":51};
const T=16, sc=new Int16Array(T**3), ex=new Uint8Array(T**3);
const key=(a,b,c)=>a*T*T+b*T+c;
function prep(){
 for(let a=0;a<=14;a++)for(let b=a;b<=14;b++)for(let c=b;c<=14;c++){
  let exact=1,x=0;
  if(!a)x=0;else if(a===1)x=Math.min(3*b+c,5*b);
  else if(old[""+a+b+c]!=null&&c<10)x=old[""+a+b+c];
  else if((a-2)+(b-2)+(c-2)>12)continue;
  else if(a*b<=14)x=local(a,b,c).best;
  else {exact=0;x=0;for(let e=0;e<=a*b;e++)for(let f=0;f<=a*c;f++)for(let g=0;g<=b*c;g++)if(Math.max(e,f,g,c*e+b*f+a*g-2*a*b*c)<=2*Math.min(e,f,g))x=Math.max(x,e+f+g);}
  for(const [i,j,k] of [[a,b,c],[a,c,b],[b,a,c],[b,c,a],[c,a,b],[c,b,a]]){sc[key(i,j,k)]=x;ex[key(i,j,k)]=exact;}
 }
}
const inc=Array.from({length:27},(_,i)=>tri.filter(t=>t.includes(i)).map(t=>t.filter(x=>x!==i)));

for(const g of gens)for(let i=0;i<27;i++)for(let j=0;j<27;j++)if(edge(i,j)!==edge(g[i],g[j]))throw Error("automorphism");
const cfg=[]; const set=new Set();
for(let z=1;z<27;z++)for(let w=1;w<27;w++)if(w!==z){
 const enc=(a,b,c)=>(27*a+b)*27+c;
 if(set.has(enc(0,z,w)))continue;
 const q=[[0,z,w]];set.add(enc(0,z,w));
 for(let i=0;i<q.length;i++)for(const g of gens){const [a,b,c]=q[i].map(j=>g[j]),n=enc(a,b,c);
  if(!set.has(n)){set.add(n);q.push([a,b,c]);}
 }
 cfg.push([z,w,q.length]);
}
function run(dp,dq){
 let gbest=0, gex=0,wit=null,witex=null;let rows=[];
 for(let B=6;B<=14-dp-dq;B++)for(const [z,w] of cfg){
  let v=Array(27).fill(2);v[0]=B;v[z]=dp;v[w]=dq;
  const list=Array.from({length:26},(_,i)=>i+1).filter(i=>i!==z&&i!==w);
  let sum=tri.reduce((s,[i,j,k])=>s+sc[key(v[i],v[j],v[k])],0);
  let uncertain=tri.reduce((s,[i,j,k])=>s+1-ex[key(v[i],v[j],v[k])],0);
  let best=-1,bex=-1,why=null,whyex=null,type={};
  function dfs(at,left){
   if(!left){if(sum>best){best=sum;why=v.slice();}if(!uncertain&&sum>bex){bex=sum;whyex=v.slice();}
    if(uncertain&&sum>=600){const s=tri.map(t=>t.map(x=>v[x]).sort((x,y)=>x-y)).filter(([a,b,c])=>!ex[key(a,b,c)]).map(x=>x.join(",")).sort().join(";");type[s]=Math.max(type[s]||0,sum);}
    return;
   }
   for(let u=at;u<list.length;u++){
    const i=list[u];const nb0=v[inc[i][0][0]]*T+v[inc[i][0][1]], nb1=v[inc[i][1][0]]*T+v[inc[i][1][1]], nb2=v[inc[i][2][0]]*T+v[inc[i][2][1]], nb3=v[inc[i][3][0]]*T+v[inc[i][3][1]], nb4=v[inc[i][4][0]]*T+v[inc[i][4][1]];
    for(let q=1;q<=Math.min(B-2,left);q++){
     const A=(2+q)*T*T,B=2*T*T,d=sc[A+nb0]+sc[A+nb1]+sc[A+nb2]+sc[A+nb3]+sc[A+nb4]-sc[B+nb0]-sc[B+nb1]-sc[B+nb2]-sc[B+nb3]-sc[B+nb4],e=ex[B+nb0]+ex[B+nb1]+ex[B+nb2]+ex[B+nb3]+ex[B+nb4]-ex[A+nb0]-ex[A+nb1]-ex[A+nb2]-ex[A+nb3]-ex[A+nb4];
     v[i]=2+q;sum+=d;uncertain+=e;dfs(u+1,left-q);v[i]=2;sum-=d;uncertain-=e;
    }
   }
  }
  dfs(0,14-B-dp-dq);if(best>gbest){gbest=best;wit=why;}if(bex>gex){gex=bex;witex=whyex;}rows.push({B,z,w,best,bex,type});
 }
 return {dp,dq,gbest,gex,wit,witex,rows};
}
prep();const ans=[run(1,1),run(0,1),run(0,0)];if(set.size!==27*26*25||ans.map(x=>x.gbest).join()!=="617,594,576"||ans.some(x=>x.gex!==x.gbest))throw Error("global certificate");console.log(ans.map(x=>[x.dp,x.dq,x.gbest,x.witex]));

```
