# Exact width-24 Rule 30 strip: one cycle attains both conditional rates

The [combined width-23 forbidden-prefix certificate](https://github.com/eliottcassidy2000/math/blob/9e91ef717d0b6f64a3fcbc8a71daf7f119e101bc/research/hadamard-rule30-width23-product-with-all-width24-forbidden-rotations.md#follow-up-merge-the-independently-found-cuts) bounded the two rates at width 24 without assuming its witnesses lift. The full **exact** width-24 subset graph now closes that distinction. There are **14,840 reachable states and 26,564 labeled edges**. The same unique critical cycle attains both rates, and it really lifts to the width-24 free-exterior strip:

    start prefix from the all-state first-mark filter: 213414134
    critical return word:                              11341113414111341113414134

The return has five gaps with three zeros, 26 gaps total, and 83 zero-phase samples. For any segment of complete gaps, with K three-zero gaps, m total gaps and L=Σ(g+1), the exact strip inequalities are

    26K−5m ≤147,         83K−5L ≤441.

Thus the optimal limiting strip fractions are 5/26 of the gaps and 20/83 of elapsed time. The finite constants are themselves sharp: seven consecutive three-zero gaps attain both in the strip. The repeatable cycle is a statement about the finite free-exterior model; it is not a construction in the fixed-singleton orbit. If that orbit's center eventually alternates, these are necessary upper bounds on its retained neighbor. They do not exclude alternation.

## Exact graph and certificates

Represent the right strip by a 24-bit word. At alternating center phase, branch at every update on the **exterior input** only, not on a fictitiously free retained output. Group two updates into a zero-phase sample. For each sample bit retain exactly the states with that bit at site +1 and take the union of their four possible two-step continuations. This is the deterministic subset transfer used in the [width-22 exact computation](https://github.com/eliottcassidy2000/abstract-structures/blob/423b7f00a5b3b544cd2861d1e59256457fc4f127/abstract-concepts/rule30-width22-exact-gap-and-time-share.md). The width-4 projection gives the necessary gap alphabet 1,2,3,4. A gap edge consumes its zeros and the following mark.

The replay constructs every reachable subset, sorts its full member list before testing equality, and compares exact arrays even when hash keys match. Temporary two-step successors are deduplicated without sorting until a potential graph state is emitted. Initialize a potential to zero at every vertex and relax the corresponding integer edge weight until every edge satisfies the potential inequality. Nonnegativity means the final maximum bounds every interval regardless of its starting vertex. Peeling vertices without an incoming or outgoing tight edge leaves exactly the named 26-edge cycle for each weighting. The finite cycle can be repeated: for every finite repetition the matching set is nonempty, and the infinite realization in the strip follows by finite branching. Even though sharp here, those sharpness witnesses need not survive at larger widths.

## Standalone replay

This enumerates the actual 24-site subset graph; it can take several minutes and uses substantial memory. The sorted state assignments, counts, potentials and explicit cycle are all checked.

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
const {E}=graph(24);
if(E.length!==14840||E.flat().filter(v=>v>=0).length!==26564)throw Error("state count");
const G=audit(E,5,26,0),L=audit(E,5,83,1);
const prefix="213414134",word="11341113414111341113414134",walk=(u,s)=>{for(const g of s){if(u<0)return -1;u=E[u][+g-1];}return u;};
const a=walk(0,prefix);
if(a!==3035||walk(a,word)!==a||walk(0,"3333333")<0)throw Error("witness");
if(G.peak!==147||L.peak!==441||G.tight!==26||L.tight!==26||String(G.edges)!==String(L.edges)||G.wit!==word||L.wit!==word)throw Error("potential or tight graph");
const exact=new Set();let u=a;
for(const g of word){const v=E[u][+g-1];exact.add([u,v,+g].join());u=v;}
if(exact.size!==26||G.edges.some(e=>!exact.has(e.join())))throw Error("not unique");
console.log(E.length,G.peak,L.peak,a,word);
```
