'use strict';
const assert=require("node:assert/strict");
const U=[0,11,17,26,30,21,15,4], b=34,c=44;
const want25=new Set([...U,...U.map(x=>x^b)]),want29=new Set([...want25,...[...want25].map(x=>x^c)]);
const S=new Set([...U.slice(1).map(x=>x^b),c,b^c]);
function edgeList(n,del=[]) {
  const E=[];for(let i=1;i<=n;i++)for(let j=i+1;j<=n;j++)
    if(!del.includes(i)&&!del.includes(j)&&Number.isInteger(Math.sqrt(i+j)))E.push([i,j]);
  return E;
}
function space(n,E) {
  const ad=Array.from({length:n+1},()=>[]), p=Array(n+1).fill(-1);
  for(const [x,y] of E) {
    const col=1<<(Math.sqrt(x+y)-2);
    ad[x].push([y,col]);ad[y].push([x,col]);
  }
  const R=new Set([0]);
  for(let i=1;i<=n;i++)if(p[i]<0){
    p[i]=0;const q=[i];
    while(q.length){const u=q.pop();for(const [v,l] of ad[u]){
      if(p[v]<0){p[v]=p[u]^l;q.push(v);}
      else for(const r of [...R])R.add(r^p[v]^p[u]^l);
    }}
  }
  return [...R].sort((a,b)=>a-b);
}
const sorted=xs=>[...xs].sort((a,b)=>a-b);
for(const n of [20,24,25,28,29,32]) {
  const W=space(n,edgeList(n));
  assert.deepEqual(W,sorted(n<25?U:n<29?want25:want29));
  assert(W.every(x=>(((x>>1)^(x>>3)^(x>>5))&1)===0));
}
assert.deepEqual(edgeList(25).filter(e=>e.includes(25)),[[11,25],[24,25]]);
assert.deepEqual(edgeList(29).filter(e=>e.includes(29)),[[7,29],[20,29]]);
const R=(n,del)=>space(n,edgeList(n,del));
const rankRows=[[20,3,2,2,2,1],[25,4,4,3,3,1],[29,5,5,4,5,3],[32,5,5,4,5,4]];
for(const [n,...row] of rankRows){
 assert.deepEqual([[],[2],[3],[11],[2,3,11]].map(d=>Math.log2(R(n,d).length)),row);
}
assert.deepEqual(R(20,[2]),[0,11,17,26]);assert.deepEqual(R(20,[11]),[0,11,17,26]);
assert.deepEqual(R(20,[3]),[0,4,26,30]);assert.deepEqual(R(25,[11]),sorted(U));
for(let n=29;n<=32;n++)assert.deepEqual(R(n,[3]),sorted([...want29].filter(x=>!(x&1))));

const witnesses={
  38:[1,8,17,19,6,3,13,12,4,5,11,25,24],
  41:[1,3,22,14,11,25,24],
  45:[1,3,13,12,24,25,11,5,4,21,15,10,6,19,17,8],
  51:[1,3,22,14,11,25,24,12,4,21,15,10,6,19,17,8],
  55:[1,3,13,12,4,5,11,25,24],
  56:[1,8,17,19,6,3,22,14,11,25,24],
  60:[2,14,11,25,24,12,13,23],
  14:[2,7,29,20,16,9,27,22,14],
  44:[7,9,16,20,29]
};
function sig(C){
  assert.equal(new Set(C).size,C.length);let s=0;
  for(let i=0;i<C.length;i++){
    const z=Math.sqrt(C[i]+C[(i+1)%C.length]);assert(Number.isInteger(z));
    s^=1<<(z-2);
  }
  return s;
}
assert.deepEqual(sorted(Object.keys(witnesses).map(Number)),sorted(S));
for(const s of S){
  const C=witnesses[s];assert.equal(sig(C),s);assert.equal(Math.max(...C),want25.has(s)?25:29);
}
assert.equal(sig([11,5,4,12,24,25]),34);
assert.equal(sig([7,9,16,20,29]),44);
const known32=[1,8,28,21,4,32,17,19,30,6,3,13,12,24,25,11,5,31,18,7,29,20,16,9,27,22,14,2,23,26,10,15];
assert.equal(sig(known32),0);assert.equal(known32.length,32);
const pentagon=[1,3,6,10,15];
assert.equal(sig(pentagon),11);

const repairs=[[6,19],[6,30],[19,30]];
const emb=[
 [0,28,1,19,17,3,10,2,5,7,16,18,14,24,8,31,13,22,29,30,9,23,20,4,12,27,21,6,26,11,25,15],
 [0,16,1,19,28,3,17,2,30,7,29,18,14,31,8,26,20,25,21,12,9,23,10,4,11,5,22,6,13,15,24,27],
 [0,16,1,19,23,3,31,2,30,7,22,18,14,20,8,17,24,15,25,13,9,27,10,4,12,5,26,6,29,11,21,28]
];
const c5=[
 [0,2,1,2,1,2,3,1,2,3,2,3,2,1,4,1,0,4,4,0,3,0,1,4,3,2,1,2,4,3,0,1],
 [0,2,1,2,1,2,3,1,2,3,2,3,2,1,4,1,0,4,1,0,3,0,1,4,3,2,1,2,4,0,0,1],
 [0,2,1,2,1,2,3,1,2,3,2,3,2,1,4,1,0,4,1,0,3,0,1,4,3,2,1,2,4,1,0,1]
];
const c3=[0,0,1,0,1,0,1,1,0,1,0,1,0,1,2,1,0,0,1,0,1,0,1,2,1,0,1,0,2,2,2,1];

const map32=new Map([[0,0]]);
for(const [x,y] of [[24,11],[20,17],[18,30],[14,b],[15,c]])
  for(const [a,z] of [...map32])map32.set(a^x,z^y);
assert.equal(map32.size,32);
assert.deepEqual(sorted(map32.values()),sorted(want29));
assert.deepEqual(sorted([15,1,22,26,2,28,4,8,16].map(x=>map32.get(x))),sorted(S));
for(let i=0;i<repairs.length;i++){
  assert.equal(new Set(emb[i]).size,32);
  const available=edgeList(32).filter(([x,y])=>x!==repairs[i][0]||y!==repairs[i][1]);
  assert.equal(available.length,45);
  for(const [x,y] of available){
    assert(S.has(map32.get(emb[i][x-1])^map32.get(emb[i][y-1])));
    assert([1,4].includes((c5[i][x-1]-c5[i][y-1]+5)%5));
  }
}
assert(edgeList(32).every(([x,y])=>c3[x-1]!==c3[y-1]));
const triangles=[];
for(let x=1;x<=32;x++)for(let y=x+1;y<=32;y++)for(let z=y+1;z<=32;z++)
  if([x+y,y+z,z+x].every(t=>Number.isInteger(Math.sqrt(t))))triangles.push([x,y,z]);
assert.deepEqual(triangles,[[6,19,30]]);

// Cut spectrum: each fundamental circuit contributes one syndrome bit.
function census(n,E,maxk){
 const ad=Array.from({length:n+1},()=>[]), v=Array(n+1).fill(null), R=[];
 E.forEach(([x,y],j)=>{ad[x].push([y,j]);ad[y].push([x,j]);});
 for(let i=1;i<=n;i++)if(v[i]===null){
   v[i]=0n;const todo=[i];
   while(todo.length){const x=todo.pop();for(const [y,e] of ad[x]){
     const m=v[x]^(1n<<BigInt(e));
     if(v[y]===null){v[y]=m;todo.push(y);}
     else{const r=m^v[y];if(r&&!R.includes(r))R.push(r);}
   }}
 }
 const C=E.map((_,i)=>R.reduce((a,r,j)=>a+Number(r>>BigInt(i)&1n)*(1<<j),0));
 const t=C.reduce((a,b)=>a^b,0);
 function count(j,k,s) {
   if(k===0)return Number(s===t);
   let out=0;for(;j+k<=C.length;j++)out+=count(j+1,k-1,s^C[j]);
   return out;
 }
 for(let k=0;k<=maxk;k++){const cnt=count(0,k,0);if(cnt)return [E.length,k,cnt];}
 return null;
}
const datasets=[25,29,32].map(n=>census(n,edgeList(n),5));
for(const [a,b] of repairs)datasets.push(census(32,edgeList(32).filter(([x,y])=>x!==a||y!==b),5));
assert.deepEqual(datasets,[[32,2,5],[40,3,4],[46,5,28],[45,5,74],[45,4,14],[45,4,14]]);

console.log({signatureRanks:[3,4,5],rankRows,verifiedSpanningEmbeddings:3,verifiedGeneratorCircuits:9,cutCensus:datasets});
