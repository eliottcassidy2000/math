'use strict';

const V=Array.from({length:16},(_,m)=>[m&1,m>>3&1,1-(m>>1&1),1-(m>>2&1)]),Q=[];
const full=65535,Y=257,B=full^Y;
for(let i=0;i<4;i++)for(let j=i;j<4;j++){
 const reports=V.map(a=>a.slice(i,j+1).reduce((s,x)=>s+x,0));
 const out=Array(j-i+2).fill(0);
 for(let m=0;m<16;m++)out[reports[m]]|=1<<m;Q.push({i,j,reports,out});
}
const memo=new Map();
function go(d,a,b){
 if(!((a|b)&Y)||!((a|b)&B))return true;if(!d)return false;
 const id=[d,a,b].join();if(memo.has(id))return memo.get(id);
 const ok=Q.some(o=>[...o.out,0].every(p=>go(d-1,a&p,(a&(full^p))|(b&p))));
 memo.set(id,ok);return ok;
}
const C=new Set();
for(let a of [0,8])for(let b=0;b<16;b++)if(b&7)
 C.add(Q.reduce((s,q,i)=>s+((q.reports[a]!==q.reports[b])<<i),0));
function fixed(d){
 function test(k,r,b){
  if(!k)return r.every(x=>x>=d);
  if(r.some(x=>x+k<d))return false;
  for(let i=b;i<Q.length;i++)if(test(k-1,r.map((v,j)=>v+(([...C][j]>>i)&1)),i))return true;
  return false;
 }
 for(let k=d;k<=2*d;k++)if(test(k,Array(C.size).fill(0),0))return k;
}
const result={adaptiveFour:go(4,full,0),adaptiveFive:go(5,full,0),fixedOneErasure:fixed(2),fixedOneLie:fixed(3)};
if(String(Object.values(result))!=="false,true,4,6")throw Error(JSON.stringify(result));

console.log(JSON.stringify(result));

function budget(f){
 const raw=[0,1,2,3,1,2,1,2],groups={};
 for(let m=0;m<16;m++){const z=f(raw[m&7]);groups[z]=(groups[z]||0)|(1<<m);}
 const parts=Object.values(groups), seen=new Map(), first=new Map();
 function run(n,a,b){
  if(parts.some(p=>!((a|b)&~p)))return true;if(!n)return false;
  const key=[n,a,b].join();if(seen.has(key))return seen.get(key);
  const q=Q.find(o=>[...o.out,0].every(p=>run(n-1,a&p,(a&(full^p))|(b&p))));
  seen.set(key,!!q);if(q)first.set(key,[q.i,q.j]);return !!q;
 }
 if(run(5,full,0)||!run(6,full,0))throw Error("budget");
 return first.get([6,full,0].join());
}
console.log(JSON.stringify({jointCap:{depth:6,first:budget(x=>Math.min(2,x))},jointHeight:{depth:6,first:budget(x=>x)}}));
