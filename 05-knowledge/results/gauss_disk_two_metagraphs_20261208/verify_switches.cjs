'use strict';
const a=require('node:assert/strict');
const A=[[9,28],[17,32],[23,24]], B=[[9,32],[17,24],[23,28]];
const sort=a=>a.sort((x,y)=>x-y);
const profile=P=>[sort(P.map(v=>v[0])),sort(P.map(v=>v[1])),sort(P.map(([x,y])=>x*x+y*y))];
a.deepEqual(profile(A),profile(B));
a.deepEqual(profile(A)[2],[865,1105,1313]);
function oddGirth(ex) {
 const vs=ex.reduce((q,e)=>q.flatMap(v=>Array.from({length:e+1},(_,i)=>[...v,i])),[[]]);
 const keys=vs.map(v=>v.join(',')), index=new Map(keys.map((s,i)=>[s,i]));
 const rep=v=>Math.min(index.get(v.join(',')),index.get(v.map((x,i)=>ex[i]-x).join(',')));
 const n=vs.length,g=Array.from({length:n},()=>new Set());let loops=0;
 for(let i=0;i<n;i++)for(let j=0;j<ex.length;j++)if(vs[i][j]<ex[j]){
  const w=vs[i].map((x,k)=>x+(k===j)),x=rep(vs[i]),y=rep(w);
  if(x===y)loops++;
  g[x].add(y);g[y].add(x);
 }
 let best=Infinity;
 for(let s=0;s<n;s++){
  const dist=new Map([[2*s,0]]),q=[2*s];
  for(let i=0;i<q.length;i++){const k=q[i],v=k>>1,l=k&1;
   for(const u of g[v]){
    const t=2*u+(1-l);if(!dist.has(t)){dist.set(t,dist.get(k)+1);q.push(t);}
   }
  }
  best=Math.min(best,dist.get(2*s+1)??Infinity);
 }
 return [best,loops];
}
for(const ex of [[1],[2],[3],[1,1],[1,1,1],[1,2,1],[2,3,4],[2,3,1,1],[1,1,1,1,1]]){
 const r=ex.filter(e=>e%2).length;
 a.deepEqual(oddGirth(ex),[r%2?r:Infinity,+(r===1)]);
}
console.log('Verified the sharp three-way tomography trade and quotient odd girth.');
