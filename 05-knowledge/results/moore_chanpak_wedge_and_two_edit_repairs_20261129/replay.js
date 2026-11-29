'use strict';
const assert=require('node:assert/strict');
function moore(d){
 const n=d*d+1, E=[], add=(a,b)=>E.push([a,b]);
 if(d===2){for(let a=0;a<5;a++)add(a,(a+1)%5);}
 if(d===3){
  const sets=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)sets.push((1<<a)|(1<<b));
  for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)if(!(sets[a]&sets[b]))add(a,b);
 }
 if(d===7)for(let i=0;i<5;i++)for(let x=0;x<5;x++){
  add(5*i+x,5*i+(x+1)%5);add(25+5*i+x,25+5*i+(x+2)%5);
  for(let j=0;j<5;j++)add(5*i+x,25+5*j+(x+i*j)%5);
 }
 const m=E.length;
 if(d%2)for(let a=0;a<n;a++)add(a,n);
 const nbr=Array.from({length:n+1},()=>[]);
 E.forEach(([a,b],k)=>{nbr[a].push([b,k]);nbr[b].push([a,k]);});
 const used=new Set,stack=[0],O=[];
 while(stack.length){
  const a=stack.at(-1),e=nbr[a].pop();
  if(!e){stack.pop();continue;}
  const [b,k]=e;if(used.has(k))continue;
  used.add(k);if(k<m)O.push([a,b]);stack.push(b);
 }
 assert(O.length===n*d/2);
 const idx=(u,v)=>Math.min(u,v)*n+Math.max(u,v);
 const und=new Set(O.map(([u,v])=>idx(u,v)));
 const near=Array.from({length:n},()=>[]);
 O.forEach(([u,v])=>{near[u].push(v);near[v].push(u);});
 const wedges=new Set;
 for(const L of near){
  assert.equal(L.length,d);
  for(let j=0;j<d;j++)for(let i=0;i<j;i++){
   const a=idx(L[i],L[j]);assert(!und.has(a)&&!wedges.has(a));wedges.add(a);
  }
 }
 assert.equal(und.size+wedges.size,n*(n-1)/2);
 function force(Q){
  const out=Array.from({length:n},()=>[]),ins=Array.from({length:n},()=>[]);
  for(const [a,b] of Q){out[a].push(b);ins[b].push(a);}
  const f=new Map;
  for(let v=0;v<n;v++)for(const a of ins[v])for(const b of out[v]){
   const k=idx(a,b);assert(!f.has(k));f.set(k,b);
  }
  return [f,out.map(x=>x.length)];
 }
 const [f,out]=force(O),max=n*Math.floor(d*d/4);
 assert.equal(f.size,max);let eligible=0;
 O.forEach(([a,b],i)=>{
  const T=O.slice();T[i]=[b,a];
  const [g]=force(T);
  const good=d%2&&out[a]===Math.ceil(d/2)&&out[b]===Math.floor(d/2);
  assert.equal(g.size===max,Boolean(good));
  if(good){
   ++eligible;let extra=0,removed=0;
   for(const [k,v] of g){if(!f.has(k))++extra;else assert.equal(f.get(k),v);}
   for(const k of f.keys())if(!g.has(k))++removed;
   assert.equal(extra,d-1);assert.equal(removed,d-1);
  }
 });
 if(d%2){
  const cut=O.filter(([a,b])=>out[a]!==out[b]).length;
  assert.equal(eligible,(cut+n/2)/2);
 }
 console.log('degree',d,'closures',max,'eligible edges',eligible);
}
[2,3,7].forEach(moore);
function H(A){
 const D=new Int32Array(2048);
 for(let i=0;i<8;i++)D[8*(1<<i)+i]=1;
 for(let s=1;s<255;s++)for(let i=0;i<8;i++)if(D[8*s+i])
  for(let j=0;j<8;j++)if((A[i]>>j&1)&&!(s>>j&1))D[8*(s|1<<j)+j]+=D[8*s+i];
 return D.slice(8*255).reduce((a,b)=>a+b,0);
}
const ps=[];for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)ps.push([i,j]);
const flip=(A,[i,j])=>A.map((z,k)=>z^(k===i?1<<j:k===j?1<<i:0));
for(const A of [[102,252,248,241,225,192,128,1],[50,252,249,241,224,192,129,1]]){
 assert.equal(H(A),63);
 const B=ps.map(e=>flip(A,e)),mid=B.map(H),hits=[];
 for(let i=0;i<28;i++)for(let j=i+1;j<28;j++)if(H(flip(B[i],ps[j]))===65)
  hits.push([ps[i],ps[j],mid[i],mid[j]]);
 assert.equal(hits.length,3);
 const C=B[mid.indexOf(61)];
 for(let i=0;i<8;i++){
  let seen=1<<i;
  for(let k=0;k<8;k++)for(let z=0;z<8;z++)if(seen>>z&1)seen|=C[z];
  assert.equal(seen,255);
 }
 assert.equal(hits.flatMap(x=>x.slice(2)).filter(h=>61<=h&&h<=65).join(','),'61');
 console.log(JSON.stringify(hits));
}
