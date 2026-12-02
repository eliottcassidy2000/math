"use strict";
const assert=require("node:assert/strict");

const F=Array.from({length:49},(_,i)=>[Math.floor(i/7),i%7]);const id=(x,y)=>((x%7+7)%7)*7+(y%7+7)%7;
const add=(a,b)=>id(F[a][0]+F[b][0],F[a][1]+F[b][1]);
const mul=(a,b)=>id(F[a][0]*F[b][0]-F[a][1]*F[b][1],F[a][0]*F[b][1]+F[a][1]*F[b][0]);
const cj=a=>id(F[a][0],-F[a][1]), norm=a=>mul(a,cj(a)), inv=[0,1,4,5,2,3,6];
const pt=(x,y)=>{const a=[...F[x],...F[y]],s=inv[a.find(v=>v)];return a.reduce((v,w)=>7*v+w*s%7,0)};
const points=[...new Set(F.flatMap((_,x)=>F.flatMap((_,y)=>x||y?[pt(x,y)]:[])))].sort((a,b)=>a-b), I=new Map(points.map((v,i)=>[v,i]));
const affine=(a,b)=>F.slice(1).map((_,t)=>I.get(pt(t+1,add(mul(a,t+1),mul(b,cj(t+1)))))).filter((v,i,a)=>a.indexOf(v)===i).sort((a,b)=>a-b);

const dirs=[1,7,8,9,10,11,12,13], occupied=new Set([...affine(0,0),...affine(0,7)]);

let full=new Map();
for(let a=0;a<49;a++)for(let b=0;b<49;b++){let line=affine(a,b);full.set(line.join(),{line,a,b});}
for(const x of dirs)for(const v of dirs)for(let b=0;b<49;b++){
const line=[...Array(7)].map((_,t)=>I.get(pt(x,add(b,mul(t*7,v)))));line.push(I.get(pt(0,v)));line.sort((a,b)=>a-b);full.set(line.join(),{line,a:-1,b:-1});}
let L=dirs.map(v=>I.get(pt(0,v))).sort((a,b)=>a-b);full.set(L.join(),{line:L,a:-2,b:-1});
const f=[...full.values()];if(f.length!==2850)throw Error(f.length);
const pair=Array.from({length:400},()=>new Int32Array(400).fill(-1));f.forEach(({line},i)=>line.forEach(p=>line.forEach(q=>{if(p!==q){if(pair[p][q]>=0)throw Error("pair");pair[p][q]=i;}})));

const data={"pairs":[[0,141],[11,104],[21,72],[19,92],[37,76],[54,83],[50,86],[45,77],[41,91],[28,62],[3,60],[15,102],[17,82],[25,95],[42,59],[51,61],[32,78],[33,96],[2,210],[46,94],[35,70],[34,101],[27,99],[6,257],[56,67],[47,84],[20,65],[31,87],[44,85],[53,75],[5,306],[1,356],[36,105],[24,90],[12,88],[30,58],[55,97],[18,63],[4,13],[7,160],[40,93],[48,103],[22,68],[43,66],[9,73],[23,74],[38,81],[10,79]],"excess":[17,22,26,30,34,39],"deficit":[12,14,25,31,35,44],"dropped":[[34,101],[36,105],[28,62],[43,66],[51,61],[23,74]]};
const spread=[0,7,...data.pairs.map(([p,q])=>pair[p][q])];
assert.equal(new Set(spread).size,50);
assert.equal(new Set(spread.flatMap(i=>f[i].line)).size,400);
const drop=new Set(data.dropped.map(([p,q])=>pair[p][q]));
const counts=Array(49).fill(0);
for(const j of spread){const {a,b}=f[j];assert(a===-1||a===0&&(j===0||j===7)||a>0&&b!==0);if(a>=0)counts[a]++;}
const delta=counts.map((c,a)=>c-(a===0?2:norm(a)===7?0:1));
assert.deepEqual(delta.flatMap((x,i)=>x===1?[i]:[]),data.excess);
assert.deepEqual(delta.flatMap((x,i)=>x===-1?[i]:[]),data.deficit);
assert.deepEqual([...drop].map(i=>f[i].a).sort((a,b)=>a-b),data.excess);
const C=407;
const transfer=new Map([[867,12],[1101,14],[1302,25],[1498,31],[1692,35],[1940,44]]);
for(const mode of [51,57,"transport"]){
 const repaired=mode==="transport"; const cuts=new Set();const incoming=new Map();
 if(repaired)for(const [id,d] of transfer){
  const {a,b}=f[id];
  assert(spread.includes(id)&&data.excess.includes(a)&&data.deficit.includes(d));
  const dist=norm(add(a,mul(42,d)));
  assert(norm(b)!==dist);
  cuts.add(id);let n=0;
  for(let c=1;c<49;c++)if(norm(add(b,mul(42,c)))===dist){cuts.add(49*d+c);n++;}
  assert.equal(n,8);incoming.set(d,id);
 }
 
 const G=Array.from({length:3250},()=>[]);
 const link=(p,q)=>{G[p].push(q);G[q].push(p);};
 for(const [j,{line,a,b}] of f.entries()){
  for(const p of line)link(p,400+j);
  if(a>=0&&b===0)link(400+f.length-1,400+j);
  if(a>=0&&b>0&&!(mode===57&&drop.has(j))&&!cuts.has(j))link(400+49*a,400+j);
 }
 if(repaired)for(const [d,id] of incoming)link(400+49*d,400+id);
 for(const id of spread)if(id!==0&&id!==7&&!(mode===51&&drop.has(id)))link(C,400+id);
 let m=0,reached=null;
 for(const [v,N] of G.entries()){
  assert(N.length<=57);m+=N.length;const visited=new Set([v,...N]);assert.equal(visited.size,N.length+1);
  for(const u of N)for(const z of G[u])if(z!==v){assert(!visited.has(z),[v,z]);visited.add(z);}
  if(v===C)reached=visited;
 }
 assert.equal(G[C].length,repaired?57:mode);
 assert.equal(G.at(-1).length,57);
 for(let a=0;a<49;a++)assert.equal(G[400+49*a].length,57-((mode===57||repaired)&&data.excess.includes(a)?1:0)-(repaired&&data.deficit.includes(a)?7:0));
 if(mode===57){
  assert.equal(reached.size,980);
  for(const a of data.deficit)assert(!reached.has(400+49*a));
 }
 if(repaired)for(let a=0;a<49;a++)assert(reached.has(400+49*a));
 console.log({mode,edges:m/2,childRadiusTwo:reached.size});
}
// Signed shortcut Collatz and the golden shadow.
const T=x=>x%2n?(3n*x-1n)/2n:x/2n;
const U=[5n,1n,9n,4n,3n];
const fib=[0n,1n];for(let i=2;i<=405;i++)fib.push(fib[i-1]+fib[i-2]);
let z=0n;
for(let m=1;m<=100;m++){
 const D=16n**BigInt(m),Q=27n**BigInt(m),u=U[(m-1)%5],a=(19n+D*u)/11n;
 assert.equal(11n*a,19n+D*u);
 assert(a>0n&&a<=D);
 let cur=a;for(let i=0;i<4*m;i++){assert.equal(cur%2n,BigInt(i%4!==3));cur=T(cur);}
 assert.equal(11n*cur,19n+Q*u);
 z+=fib[4*m-2]+fib[4*m-1]+fib[4*m];
 const indices=[2,4*m+1,...Array.from({length:m-1},(_,j)=>4*j+7)].sort((a,b)=>a-b);
 assert(indices.every((v,i)=>i===0||v-indices[i-1]>=2));
 assert.equal(z,indices.reduce((s,i)=>s+fib[i],0n));
 assert.equal(z%6n,0n);
}
console.log("100 exact address, orbit and Zeckendorf checks");

const generators = [[0,218,1],[0,239,1],[9,73,1],[9,86,1],[10,79,1],[11,81,1],[15,59,2],[15,86,2],[18,82,1],[19,69,1]];
function decode(x){const u=[];for(let j=0;j<4;j++){u.unshift(x%7);x=Math.floor(x/7);}return [id(u[0],u[1]),id(u[2],u[3])];}
const coords=points.map(decode);
const perms=h=>coords.map(([x,y])=>I.get(pt(mul(h,x),mul(cj(h),y))));
const pow=(g,k)=>g.map((_,x)=>{for(let j=0;j<k;j++)x=g[x];return x;});
const rot=F.slice(1).map((_,i)=>perms(i+1)).find(g=>pow(g,4).some((v,i)=>v!==i)&&pow(g,8).every((v,i)=>v===i));
const refl=coords.map(([x,y])=>I.get(pt(cj(x),cj(y))));
const dihedral=Array.from({length:8},(_,i)=>pow(rot,i)).flatMap(g=>[g,refl.map(i=>g[i])]);
const marked=new Set([...f[0].line,...f[7].line]);const weights=new Map();
for(const [p,q,w] of generators){
 const [a,b]=f[pair[p][q]].line;
 const orb=new Set(dihedral.map(g=>pair[g[a]][g[b]]));assert.equal(orb.size,16);
 for(const i of orb){assert(!weights.has(i));weights.set(i,w);}
}
const slots=new Map();const frame=[...weights].map(([i,w])=>{
 const {line,a,b}=f[i];assert(line.every(p=>!marked.has(p)));
 const sites=a>0?[...line,400+a]:line;
 if(a>0)assert(norm(a)!==7&&b>0);
 for(const p of sites)slots.set(p,(slots.get(p)||0)+w);
 return sites;
});
assert.equal(frame.length,160);assert.equal(slots.size,424);
assert([...slots.values()].every(w=>w===4));
const pos=new Map();const bit=frame.map((_,i)=>{let b=1n<<BigInt(i);pos.set(b,i);return b;});
const neigh=frame.map((row,i)=>frame.reduce((m,s,j)=>i!==j&&s.every(p=>!row.includes(p))?m|bit[j]:m,0n));
let max=0,calls=0;
function clique(P,k) {
 calls++;
 if(!P){max=Math.max(max,k);return;}
 let R=P,t=0,order=[], bound=[];
 while(R){
  t++;
  let Q=R;
  while(Q){const b=Q&-Q,i=pos.get(b);order.push(i);bound.push(t);R^=b;Q&=~(b|neigh[i]);}
 }
 for(let p=order.length-1;p>=0;p--){
  if(k+bound[p]<=max)return;
  const i=order[p];clique(P&neigh[i],k+1);P^=bit[i];
 }
}
clique((1n<<160n)-1n,0);assert.equal(max,36);console.log({fourfoldIntegerLines:max,cliqueNodes:calls});
