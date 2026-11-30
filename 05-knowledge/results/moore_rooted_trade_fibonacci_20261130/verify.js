const assert=require('node:assert/strict'), r=n=>Array.from({length:n},(_,i)=>i);
function bounds(cap){
 let sites=Infinity,edges=Infinity;
 for(let m=1;m<=cap;m++){
  const s=Math.max(1+m*(58-m),1+2*m,1+(57-m)**2,m===56?114:0);
  sites=Math.min(sites,s);edges=Math.min(edges,Math.ceil((s+m-1)/2));
 }
 return [sites,edges];
}
assert.deepEqual([3,21,54,55,56].map(bounds),[[2917,1460],[1297,659],[217,135],[166,110],[114,85]]);
assert.deepEqual([3,4,8,12].map(m=>1+m*(m-3)/2),[1,3,21,55]);
let removed=0, sites=new Set();
for(const j of r(56).map(x=>x+1)){
 const p=x=>(x+j)%56, original=r(56).map(p);
 const after=[...original];[after[0],after[1]]=[after[1],after[0]];
 r(56).forEach(x=>{if(original[x]!==after[x]){removed++;sites.add(x);sites.add(j*56+p(x));}});
}
assert.deepEqual([removed,sites.size],[112,114]);
const count=p=>p.filter((v,i)=>v===i).length;
for(const [old,newer] of [[1,3],[19,21],[54,56]]){
 const p=r(56); [p[old],p[old+1]]=[p[old+1],p[old]];
 const cyc=r(56-newer).map(i=>i+newer);
 cyc.forEach((x,i)=>{p[x]=cyc[(i+1)%cyc.length]});
 assert.equal(count(p),old);
 [p[old],p[old+1]]=[p[old+1],p[old]];
 assert.equal(count(p),newer);
}
console.log("Rooted trade arithmetic and strip grammar passed");
