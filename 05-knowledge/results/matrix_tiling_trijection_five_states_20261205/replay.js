// node replay.js
const assert=require('node:assert/strict');
const cls=[0,2,1,2,1,2,2,2], n=8;
function refine(gens){
 let G=[0];
 for(const a of gens)G=[...new Set([...G,...G.map(b=>a^b)])];
 const d=new Map;
 for(let u=0;u<n;u++){
  const s=G.map(a=>cls[a^u]).join('');
  if(!d.has(s))d.set(s,[]);
  d.get(s).push(u);
 }
 return [...d.values()];
}
assert.deepEqual(refine([]),[[0],[1,3,5,6,7],[2,4]]);
assert.deepEqual(refine([7]),[[0],[1,6],[2,4],[3,5],[7]]);
assert.equal(refine([7,1]).length,6);
assert.equal(refine([7,2]).length,8);
assert.equal(refine([7,4]).length,8);
const Q=Array.from({length:3},()=>Array(3).fill(0));
for(let u=0;u<n;u++)Q[cls[u]][cls[u^7]]++;
assert.deepEqual(Q,[[0,0,1],[0,0,2],[1,2,2]]);
assert.equal(Q[0].reduce((s,v,i)=>s+v*Q[i][1],0),2);
assert.equal(cls[(0^7)^7],0);
const layer=new Set;
for(let m=0;m<512;m++){
 let X=[],Y=[],D=[];
 for(let i=0;i<3;i++){
  D.push(m>>(3*i+i)&1);
  for(let j=i+1;j<3;j++){X.push(m>>(3*i+j)&1);Y.push(m>>(3*j+i)&1)}
 }
 layer.add([X.join(''),Y.join(''),D.join('')].join('/'));
}
assert.equal(layer.size,512);
console.log('Tiling layers, five-state refinement, and the false composition checked.');
