'use strict';
const assert=require('node:assert/strict');
const N=19*37*27,M=19*37;
const mod=(x,m)=>(x%m+m)%m;
const U=[];for(let j=0,x=1;j<36;j++,x=2*x%N)U.push(x);
function census(m){let S=new Set([0]),r=[];for(let k=1;k<=4;k++){S=new Set([...S].flatMap(x=>U.map(y=>(3*x+y)%m)));const layers=Array(m===N?27:1).fill(0);for(const x of S)layers[x%layers.length]++;r.push([S.size,layers]);}return r;}
assert.deepEqual(census(M).map(x=>x[0]),[36,594,703,703]);
const A=census(N);assert.deepEqual(A.map(x=>x[0]),[36,1170,12060,12654]);
for(let k=0;k<4;k++)for(let y=0;y<27;y++)assert.equal(A[k][1][y],y%3?[2,65,670,703][k]:0);
for(let a=0;a<36;a++)for(let b=0;b<36;b++)for(let c=0;c<36;c++){
 let y=0;for(let i=0;i<108;i++)y=mod((([a,b+36,c+72].includes(i)?3*y+1:y))*((N+1)/2),N);
 assert.equal(y,(9*U[a]+3*U[b]+U[c])%N);
}
function land(x,w){for(const d of w){assert.equal(x%2,d==='O'?1:0);x=d==='O'?(3*x+1)/2:x/2;}return x;}
for(let j=0;j<100;j++){assert.equal(land(27+1024*j,'OOEOOOOOEO'),182+6561*j);assert.equal(land(63+2304*j,'OOOOOOEE'),182+6561*j);}
console.log('Two/three/four-odd thresholds, fixed word construction and the 27→182←63 bridge checked.');

function first(m,k,goal){const S=Array.from({length:k+1},(_,i)=>new Set(i===0?[0]:[]));let bit=1,last=0;
for(let j=1;j<=144;j++){for(let l=k;l>=1;l--)for(const y of S[l-1])S[l].add((3*y+bit)%m);if(S[k].size===goal)return [j,last];last=S[k].size;bit=2*bit%m;}
throw Error('no coverage');}
assert.deepEqual(first(M,3,703),[35,701]);assert.deepEqual(first(N,4,12654),[44,12652]);
console.log('Minimal fixed word lengths: 35 for the two prime clocks, 44 with all 27 digits.');
