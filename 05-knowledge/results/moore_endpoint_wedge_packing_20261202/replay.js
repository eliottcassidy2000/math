'use strict';
const ok=(v,m)=>{if(!v)throw Error(m);};
const C=(n,k)=>{let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return x;};
const key=(...xs)=>xs.join(',');
const mod=(x,m)=>(x%m+m)%m;
function make(d,delta){
 const s=d-1,N=d*d+1,head=i=>1+i,leaf=(i,x)=>1+d+i*s+x,adj=Array.from({length:N},()=>new Set());
 function add(x,y){adj[x].add(y);adj[y].add(x);}
 for(let i=0;i<d;i++){
  add(0,head(i));
  for(let x=0;x<s;x++) add(head(i),leaf(i,x));
  for(let j=i+1;j<d;j++)for(let x=0;x<s;x++)add(leaf(i,x),leaf(j,mod(x+delta(i,j),s)));
 }
 const map=(i,j,x)=>mod(x+(i<j?delta(i,j):-delta(j,i)),s);
 ok(adj.every(a=>a.size===d),'regular');
 return {d,s,N,head,leaf,adj,map};
}
function triple(g,T,c,extend=false){
 const {s,head,leaf,map}=g,[i,j]=T.filter(x=>x!==c),out=[];
 const row=x=>[leaf(i,map(c,i,x)),leaf(c,x),leaf(j,map(c,j,x))];
 for(let x=extend?2:0;x<s;x++)out.push(row(x));
 if(extend)for(const b of T)out.push([leaf(b,b===c?0:map(c,b,0)),head(b),leaf(b,b===c?1:map(c,b,1))]);
 return out;
}
function packing(g,W,size){
 const V=W.flat();
 ok(V.length===size&&new Set(V).size===size,'vertex-disjoint round');
 ok(W.every(([a,b,c])=>g.adj[b].has(a)&&g.adj[b].has(c)),'actual wedge contacts');
}
function endpoint(g){
 const {d,s,map}=g;let pairs=0,energy=0,bad=0;
 for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)for(let x=0;x<s;x++){
  const hist=new Int32Array(s);
  hist[map(i,j,x)]++;
  for(let k=0;k<d;k++)if(k!==i&&k!==j)hist[map(k,j,map(i,k,x))]++;
  ok(hist.reduce((a,b)=>a+b,0)===s,'conservation');
  if(hist.some(m=>m!==1))bad++;
  for(const m of hist){pairs+=C(m,2);energy+=(m-1)**2;}
 }
 ok(energy===2*pairs,'collision energy');
 return {pairs,bad};
}
function cycles(g){
 let t=0,q=0;
 for(let x=0;x<g.N;x++)for(let y=x+1;y<g.N;y++){
  let c=0;for(const z of g.adj[x])if(g.adj[y].has(z))c++;
  if(g.adj[x].has(y))t+=c;
  q+=C(c,2);
 }
 ok(t%3===0&&q%2===0,'cycle multiplicity');
 return [t/3,q/2];
}
const pet=make(3,(i,j)=>Number(i===1&&j===2));
const sample=make(6,(i,j)=>mod(i*i+3*j+i*j,5));
const fake=make(57,()=>28);
for(const g of [pet,sample,fake]){
 const {d,N}=g, p=endpoint(g),[t,q]=cycles(g),W=[];
 for(let i=0;i<d;i+=3)W.push(...triple(g,[i,i+1,i+2],i,true));
 packing(g,W,N-1);
 ok(p.pairs===3*t+2*q,'pair-collision identity');
 if(g===pet)ok(t===0&&q===0&&p.bad===0,'Petersen');
 if(g===fake)ok(t===0&&q===3*C(57,4)*56&&p.bad===C(57,2)*56,'triangle-free negative control');
 console.log(d+': '+W.length+' wedges, '+t+' triangles, '+q+' squares, '+p.bad+' failing rows');
}
const d=6,g=sample, seen=new Set();
for(let i=1;i<d;i++)for(let j=i+1;j<d;j++){
 const A=[0,i,j],B=Array.from({length:d},(_,b)=>b).filter(b=>!A.includes(b));
 for(let c=0;c<3;c++){
  const W=[...triple(g,A,A[c]),...triple(g,B,B[c])];
  packing(g,W,d*(d-1));
  for(const [x,y,z] of W){
   const k=key(Math.min(x,z),y,Math.max(x,z));ok(!seen.has(k),'exactly one round per record');seen.add(k);
  }
 }
}
ok(seen.size===3*C(d,3)*(d-1),'complete transport resolution');
console.log('All 300 degree-six transport records resolved in 30 optimal packing rounds.');

{
 const g=pet,W=triple(g,[0,1,2],0,true),E=[];
 const forced=new Map();
 for(const [x,y,z] of W)for(const [a,b] of [[x,y],[y,z]])forced.set(key(Math.min(a,b),Math.max(a,b)),a<b);
 for(let a=0;a<g.N;a++)for(const b of g.adj[a])if(a<b)E.push([a,b]);
 const free=E.filter(([a,b])=>!forced.has(key(a,b)));
 let found=false,opt=0;
 for(let m=0;m<1<<free.length;m++){
  const dir=new Map(forced);
  free.forEach(([a,b],i)=>dir.set(key(a,b),!!(m>>i&1)));
  const out=(a,b)=>a<b?dir.get(key(a,b)):!dir.get(key(b,a));
  const score=g.adj.map((S,a)=>[...S].filter(b=>out(a,b)).length);
  const good=score.reduce((z,x)=>z+x*(g.d-x),0);
  opt=Math.max(opt,good);
  if(good===g.N*Math.floor(g.d*g.d/4)){
   const close=new Set();
   for(let y=0;y<g.N;y++)for(const a of g.adj[y])for(const b of g.adj[y])if(a!==b&&out(a,y)&&out(y,b)){
    const k=key(Math.min(a,b),Math.max(a,b));ok(!close.has(k),'unique endpoint completion');close.add(k);
   }
   ok(W.every(([a,,b])=>close.has(key(Math.min(a,b),Math.max(a,b)))),'packed wedges close too');
   found=true;break;
  }
 }
 ok(found&&opt===20,'Petersen balanced directed wedge completion');
}
