const assert=require("node:assert/strict");

function census(n){
 const ps=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)ps.push([i,j]);
 const pos=new Map(ps.map(([i,j],k)=>[i*n+j,k])), m=ps.length, full=(1<<m)-1, closing=pos.get(n-1), N=1<<m;
 const tau=t=>ps.reduce((s,[i,j],k)=>s+((t>>k&1)<<pos.get((n-1-j)*n+n-1-i)),0);
 function row(t){const a=Array(n).fill(0);for(let i=0;i+1<n;i++)a[i]|=1<<(i+1);ps.forEach(([i,j],k)=>{if(t>>k&1)a[j]|=1<<i;else a[i]|=1<<j;});return a;}
 const cls=Array(N).fill(-1), groups=new Map();
 function visit(a,p,used,out){
  if(p.length===n){let t=0;ps.forEach(([i,j],k)=>{if(a[p[j]]>>p[i]&1)t|=1<<k;});out.add(t);return;}
  for(let v=0;v<n;v++)if(!(used>>v&1)&&(!p.length||(a[p.at(-1)]>>v&1)))visit(a,[...p,v],used|1<<v,out);
 }
 for(let t=0;t<N;t++)if(cls[t]===-1){
  const O=new Set();visit(row(t),[],0,O);
  for(const z of O)cls[z]=t;groups.set(t,[...O]);
 }
 const V=t=>Math.min(cls[t],cls[tau(t)]);
 const info=new Map();
 function port(t){
  const a=Array(n).fill(0);ps.forEach(([i,j],k)=>{const h=(t>>k&1)?-1:1;a[i]+=h;a[j]-=h;});return a;
 }
 for(let t=0;t<N;t++){
  const v=V(t);if(!info.has(v))info.set(v,{B:0,K:0,Bc:0,Kc:0,PC:new Set(),PO:new Set(),rank:groups.get(v).length});
  const o=info.get(v), col=tau(t)===t?"B":"K",closed=(t>>closing&1)===1;
  o[col]++;
  if(closed)o[col+"c"]++;
  o[closed?"PC":"PO"].add(col+":"+port(t).join(","));
 }
 const edges=[];
 for(let t=0;t<N;t++)if((t>>closing&1)&&t<=tau(t))edges.push({c:V(t),o:V(t^full),b:tau(t)===t?"B":"K",t});
 const fits=(c,o,b)=>[...info.get(c).PC].some(key=>{
   if(!key.startsWith(b+":"))return false;
   const v=key.slice(2).split(",").map(x=>-Number(x));return info.get(o).PO.has(b+":"+v.join(","));
 });
 const pairs=(t)=>{
   const a=row(t); let tri=0;
   for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){const x=a[i]>>j&1,y=a[j]>>k&1,z=a[k]>>i&1;if(x===y&&y===z)tri++;}
   return tri%2;
 };
 function find(){
  for(let i=0;i<edges.length;i++)for(let j=i+1;j<edges.length;j++){
   const a=edges[i],b=edges[j];
   if(a.b!==b.b||a.c===b.c||a.o===b.o||a.c===b.o||b.c===a.o||a.c===a.o||b.c===b.o)continue;
   if(pairs(a.t)!==pairs(b.t)||pairs(a.t^full)!==pairs(b.t^full))continue;
   if(!fits(a.c,b.o,a.b)||!fits(b.c,a.o,a.b)){
    const keys=[a.c,a.o,b.c,b.o];return {n, count:groups.size, merged:info.size,a,b,replacement:[[a.c,b.o,fits(a.c,b.o,a.b)],[b.c,a.o,fits(b.c,a.o,a.b)]],keys:keys.map(k=>[k,info.get(k)])};
   }
  }
 }
 return {edges,info,find,groups,cls,tau,V,row,closing,full,N,ps,fits};
}

function packets(n){
 const G=census(n), {N,closing,row,ps,cls,tau}=G;
 const cyc=t=>{const A=row(t);let v=0;for(let k=0;k<ps.length;k++){const [i,j]=ps[k];if(A[(j+1)%n]>>((i+1)%n)&1)v|=1<<k;}return v;};
 const seen=new Set(),counts={};
 for(let t=0;t<N;t++)if(t>>closing&1){
  if(tau(cyc(tau(t)))!==(() => {let x=t;for(let j=1;j<n;j++)x=cyc(x);return x;})())throw Error("dihedral");
  if(seen.has(t))continue;
  let x=t,O=[];do{if(seen.has(x)||cls[x]!==cls[t])throw Error("orbit");seen.add(x);O.push(x);x=cyc(x);}while(x!==t);
  const l=O.length, stable=O.includes(tau(t)), fixed=O.filter(x=>tau(x)===x).length;
  if(n%l||(n/l)%2!==1||(!stable&&fixed)||(stable&&l%2&&fixed!==1)||(stable&&l%2===0&&fixed!==0&&fixed!==2))throw Error("packet");
  const key=[l,stable?"stable":"paired",fixed].join(":");
  counts[key]=(counts[key]||0)+1;
 }
 return counts;
}

const G=census(5),z=G.find();
assert.deepEqual([z.a.c,z.a.o,z.b.c,z.b.o],[4,6,22,13]);
assert.deepEqual(z.replacement,[[4,13,false],[22,6,true]]);
function led(E){
 const V=new Map([...G.info.keys()].sort((a,b)=>a-b).map(x=>[x,[0,0,0,0]]));
 for(const {b,c,o} of E){const j=b==="B"?0:2;V.get(c)[j]++;V.get(o)[j+1]++;}
 return [...V.values()];
}
const R=G.edges.map(a=>a.t===z.a.t?{...a,o:z.b.o}:a.t===z.b.t?{...a,o:z.a.o}:a);
assert.deepEqual(led(G.edges),led(R));
assert.equal(G.edges.some(a=>a.b==="B"&&((a.c===4&&a.o===13)||(a.c===13&&a.o===4))),false);
for(const k of [4,13]){
 const u=G.info.get(k);assert.equal([...G.info.values()].filter(v=>v.B===u.B&&v.K===u.K).length,1);
}
for(const n of [3,4,5,6,7]){
 const G=census(n),p=packets(n);
 for(const [v,o] of G.info){
  assert.equal(o.Bc+o.Kc,[...G.edges].filter(e=>e.c===v).reduce((s,e)=>s+(e.b==="B"?1:2),0));
  if(o.B)assert.equal(o.B%2,1);
  else assert.equal((o.K/2)%2,1);
 }
 console.log(n,p);
}
console.log("Counterfeit preserves every color/closure quota; exact port test rejects it");

for(const [n,V,E,C] of [[5,2,0,2],[6,22,157,1],[7,184,5104,1]]){
 const G=census(n),P=[...G.info].filter(([_,v])=>!v.B).map(([k])=>k);
 const S=new Set(P),edges=G.edges.filter(e=>e.b==="K"&&S.has(e.c)&&S.has(e.o));
 const parent=new Map(P.map(x=>[x,x]));
 function root(x){while(parent.get(x)!==x)x=parent.get(x);return x;}
 for(const {c,o} of edges)parent.set(root(c),root(o));
 assert.deepEqual([P.length,edges.length,new Set(P.map(root)).size],[V,E,C]);
}
