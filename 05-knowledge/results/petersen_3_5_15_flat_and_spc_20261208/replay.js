'use strict';
const assert=(x,s)=>{if(!x)throw Error(s);};
const mod=(a,n)=>(a%n+n)%n;
for(const n of [5,6,7]){
 let clean=0;
 for(let a=1;a<n;a++)for(let b=a+1;b<n;b++){
  const A=Array.from({length:n},(_,i)=>i),S=[0,a,b], graph=A.map(x=>new Set(S.map(s=>mod(x+s,n))));
  let sq=0;for(let x=0;x<n;x++)for(let y=x+1;y<n;y++){let t=[...graph[x]].filter(q=>graph[y].has(q)).length;sq+=t*(t-1)/2;}
  let diffs=S.flatMap(x=>S.filter(y=>x!==y).map(y=>mod(x-y,n)));
  assert((new Set(diffs).size===6)===(sq===0),'difference test');
  if(n===5)assert(sq===5,'all index five quotients');
  if(!sq)clean++;
 }
 assert((clean>0)===(n===7),'minimal index');
}
const duads=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)duads.push((1<<a)|(1<<b));
const E=[];for(const a of duads)for(const b of duads)if(a<b&&!(a&b))E.push([a,b]);
assert(E.length===15,'Petersen size');
for(let p=0;p<5;p++)assert(E.filter(([a,b])=>((a|b)^(31))===1<<p).length===3,'pairings per omitted label');
for(const k of [5,7,11,13,17]){
 const id=[0,[0,1,2]],s=[1,0,2],c=[1,2,0],ci=[2,0,1];
 const g=[[0,s],[0,c],[1,s],[-2,ci],[1,ci]];
 const mul=([x,a],[y,b])=>[mod(x+y,2*k),b.map(i=>a[i])];
 const ord=a=>{let u=id,i=0;do{u=mul(u,a);i++;}while(u.join()!==id.join());return i;};
 assert(g.map(ord).join()===[2,3,2*k,3*k,6*k].join(),'monodromy orders');
 assert(g.reduce(mul,id).join()===id.join(),'monodromy product');
 const L=[id],set=new Set([id.join()]);for(let i=0;i<L.length;i++)for(const a of g){const w=mul(L[i],a);if(!set.has(w.join())){set.add(w.join());L.push(w);}}
 assert(L.length===12*k,'generation');
}
console.log('Petersen fibers, forced flat squares and minimal 5–6–7 monodromies pass.');