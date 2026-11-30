const assert=require("node:assert/strict");
const mod=(x,p)=>(x%p+p)%p;
const T=x=>x%2?(3*x+1)/2:x/2;
function run(x,k=4){
 let w="";
 for(let i=0;i<k;i++){ w+=x%2; x=T(x); }
 return [w,x];
}
for(let r=0;r<48;r++){
 const [w,b]=run(r), s=w.replace(/0/g,"").length, next=new Set();
 for(let h=0;h<16;h++){
  const [v,y]=run(r+48*h); assert.equal(v,w);assert.equal(y,b+3**(s+1)*h);
  next.add(run(y)[0]);assert.equal(y%3,b%3);
 }
 assert.equal(next.size,16);
}
for(const k of [1,2,3]){
 const M=3*16**k;
 assert.equal(new Set(Array.from({length:M},(_,n)=>n%3+":"+run(n,4*k)[0])).size,M);
}
const b=[[2,3,5,7,11,13],[17,19,23,31,47],[29,41,59,71]];
const all=b.flat(), sq=n=>Number.isInteger(Math.sqrt(n));
const es=all.flatMap((x,i)=>all.slice(i+1).filter(y=>sq(x+y)).map(y=>[x,y]));
const cut = es.filter(([x,y])=>b[0].includes(x)&&!b[0].includes(y));
assert.deepEqual(cut,[[2,23],[2,47],[5,31],[5,59],[7,29],[13,23]]);
assert.equal(es.length,14);
const todo=[all[0]], seen=new Set(todo);
for(const x of todo) for(const [a,c] of es){
 const y=a===x?c:c===x?a:null;
 if(y!==null&&!seen.has(y)){seen.add(y);todo.push(y)}
}
assert.equal(seen.size,15);
const aliases=all.flatMap((x,i)=>all.slice(i+1).filter(y=>mod(x-y,48)===0).map(y=>[x,y]));
assert.deepEqual(aliases,[[11,59],[23,71]]);
for(const [x,y] of aliases) {assert.equal(run(x,4)[0],run(y,4)[0]);assert.notEqual(run(x,5)[0],run(y,5)[0]);}
assert.equal(new Set(all.map(x=>x%96)).size,15);
assert.equal(new Set(es.map(x=>x.map(y=>y%48).sort((a,b)=>a-b).join(","))).size,13);
for(const walk of [[11,5,59],[23,2,7,29,71]]){
 let start=0;
 for(let i=1;i<walk.length;i++){
  assert.ok(es.some(([x,y])=>x===walk[i-1]&&y===walk[i]||y===walk[i-1]&&x===walk[i]));
  start=walk[i]+walk[i-1]-start;
 }
 assert.equal(start,48);
}
function aliasesIn(n){
 const mem=new Map();
 for(let s=3;s<=2*n-1;s++){
  const r=s%48,v=sq(s);
  if(mem.has(r)&&mem.get(r)!==v)return s;
  mem.set(r,v);
 }
 return null;
}
assert.equal(aliasesIn(26),null);assert.equal(aliasesIn(27),52);
for(const p of all.filter(p=>p>2)){
 let m=p-1,k=0;while(m%2===0){m/=2;k++;}
 for(let j=0;j<=5;j++){
  let s=1;
  for(let z=1;z<p;z++){let a=z;for(let h=0;h<=j;h++)a=a*a%p;if(a===1)s++;}
  assert.equal(s,1+2**Math.min(k,j+1));
 }
}
const A=Array.from({length:10},(_,i)=>i+1), Q=new Set([1,3,4,5,9]);
const arrow=(x,y)=>Q.has(mod(y-x,11));
for(const x of A){
 const p=A.filter(y=>arrow(x,y));
 assert.equal(p.length,Q.has(x)?5:4);
 const q=p.filter(y=>Q.has(y)===Q.has(x));assert.equal(q.length,2);
 assert.equal(q.filter(y=>q.some(z=>arrow(y,z))).length,1);
}
const dp=Array.from({length:1<<10},()=>Array(10).fill(0));
for(let i=0;i<10;i++) dp[1<<i][i]=1;
for(let m=1;m<1<<10;m++)for(let i=0;i<10;i++)if(dp[m][i])for(let j=0;j<10;j++)if(!(m&(1<<j))&&arrow(i+1,j+1))dp[m|(1<<j)][j]+=dp[m][i];
assert.equal(dp.at(-1).reduce((a,b)=>a+b),15745);
function perms(v){return v.length?v.flatMap((x,i)=>perms(v.filter((_,j)=>i!==j)).map(w=>[x,...w])):[[]];}
const orthos=perms([1,2,3,4]).map(v=>[0,...v]).filter(v=>new Set(v.map((x,j)=>mod(x-j,5))).size===5);
assert.deepEqual(orthos,[2,3,4].map(a=>[0,1,2,3,4].map(x=>a*x%5)));
const V=Array.from({length:50},(_,v)=>[Math.floor(v/25),Math.floor(v%25/5),v%5]);
function edge(a,b){
 const [s,i,x]=a,[t,j,y]=b;
 if(s===t){if(i!==j)return false;const d=s===0?1:2;return [d,5-d].includes(mod(x-y,5));}
 return s===0?mod(y-x-i*j,5)===0:edge(b,a);
}
for(const a of V){
 assert.equal(V.filter(b=>edge(a,b)).length,7);
 for(const b of V) if(a!==b) assert.equal(Number(edge(a,b))+V.filter(c=>edge(a,c)&&edge(b,c)).length,1);
}
const R=([s,i,x])=>s===0?[s,(i+1)%5,x]:[s,i,(x+i)%5];
const S=([s,i,x])=>s===0?[s,i,mod(x-i,5)]:[s,(i+1)%5,x];
const Z=([s,i,x])=>[s,i,(x+1)%5];
const E=([s,i,x])=>s===0?[1,i,2*x%5]:[0,mod(-2*i,5),2*x%5];
for(const f of [R,S,Z,E]) for(const a of V)for(const b of V)assert.equal(edge(a,b),edge(f(a),f(b)));
for(const a of V) assert.deepEqual(R(S(a)),Z(S(R(a))));
for(const a of V) {let x=a;for(let j=0;j<8;j++)x=E(x);assert.deepEqual(x,a);}
let x=[0,1,0];for(let j=0;j<4;j++)x=E(x);assert.notDeepEqual(x,[0,1,0]);
const ones=n=>n.toString(2).replace(/0/g,"").length;
const masks=Array.from({length:32},(_,i)=>i).filter(i=>ones(i)===3);
const boards=[];
function gen(rows,counts){
 if(rows.length===5){if(counts.every(x=>x===3))boards.push(rows);return;}
 for(const k of masks){
  const c=counts.map((x,j)=>x+((k>>j)&1));
  if(c.every(x=>x<=3&&x+4-rows.length>=3))gen([...rows,k],c);
 }
}
gen([],Array(5).fill(0)); assert.equal(boards.length,2040);
const rot=(x,a)=>((x<<a)|(x>>(5-a)))&31;
const orbit=new Set(),freq=new Map(),D=new Float64Array(1024*10);
for(const b of boards){
 const key=Array.from({length:25},(_,k)=>b.map((_,i)=>rot(b[(i+Math.floor(k/5))%5],k%5)).join(",")).sort()[0];
 if(orbit.has(key))continue;
 orbit.add(key);
 const out=Array(10).fill(0);
 for(let i=0;i<5;i++){
  const im=(1<<((i+1)%5))|(1<<((i+2)%5));
  out[i]=im|(b[i]<<5);out[i+5]=im<<5;
  for(let j=0;j<5;j++)if(!(b[j]&(1<<i)))out[i+5]|=1<<j;
 }
 D.fill(0);
 for(let i=0;i<10;i++)D[(1<<i)*10+i]=1;
 for(let m=1;m<1024;m++)for(let i=0;i<10;i++)if(D[m*10+i]){
  let c=out[i]&~m;
  while(c){const t=c&-c;c^=t;D[(m|t)*10+31-Math.clz32(t)]+=D[m*10+i];}
 }
 const H=D.slice(10230).reduce((a,b)=>a+b);
 freq.set(H,(freq.get(H)||0)+1);
}
assert.equal(orbit.size,88);assert.equal(freq.size,43);
assert.equal(Math.min(...freq.keys()),15313);assert.equal(Math.max(...freq.keys()),15745);
assert.equal(freq.get(15313),1);assert.equal(freq.get(15745),1);
console.log("All exact checks passed.");
