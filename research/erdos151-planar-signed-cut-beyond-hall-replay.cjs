const assert=require('node:assert/strict');
const E=[[0,1],[1,2],[2,3],[3,0],[4,0],[4,1],[4,2],[4,3]];
const F=[[0,4,5],[1,5,6],[2,6,7],[3,7,4],[0,1,2,3]];
const b=x=>x.toString(2).replace(/0/g,'').length%2;
const fm=F.map(es=>es.reduce((s,i)=>s^(1<<i),0));
const face=s=>fm.reduce((acc,m,i)=>acc|(b(s&m)<<i),0);
const parity=x=>E.reduce((s,[i,j],k)=>s|((((x>>i)^(x>>j))&1)<<k),0);
for(let target=0;target<256;target++){
 const w=E.map((_,i)=>1+((target*23+i*i*17)%7));
 const cost=z=>w.reduce((s,v,i)=>s+v*((z>>i)&1),0);
 let primal=Infinity,dual=Infinity;
 for(let x=0;x<32;x++)primal=Math.min(primal,cost(parity(x)^target));
 for(let z=0;z<256;z++)if(face(z)===face(target))dual=Math.min(dual,cost(z));
 assert.equal(primal,dual);
}
let T=[];
for(let i=0;i<2;i++)for(let j=0;j<4;j++)for(let k=0;k<4;k++)T.push([[1,i^(j&1)],['B'+i+k,0],['C'+j+k,1]]);
T.push([['B00',0],['D',1],['E',0]]);
const vars=[...new Set(T.flat().filter(([k])=>typeof k==='string').map(([k])=>k))];
for(const x of vars.filter(k=>k[0]==='B'||k[0]==='C')){
 const fixed=T.filter(R=>R.some(([j])=>j===x)).flat().filter(([k])=>k===1).map(([k,c])=>c);
 assert.equal(fixed.length,2*fixed.reduce((a,b)=>a+b,0));
}
assert.equal(T.length,33);assert.equal(vars.length,26);
assert(T.every(R=>new Set(R.map(([_,b])=>b)).size===2));
console.log({signedDualChecks:256,liveTriangles:T.length,freeEdges:vars.length,deficiency:T.length-vars.length});
