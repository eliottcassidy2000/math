'use strict';
const assert=require('node:assert/strict');
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const per=a=>!a.length?[[]]:a.flatMap((x,i)=>per(a.filter((_,k)=>k!==i)).map(p=>[x,...p]));
const ps=per([0,1,2,3]);
function score(m){return [0,1,2,3].map(i=>E.reduce((d,[a,b],j)=>d+Number((m>>j&1)?b===i:a===i),0)).sort().join('');}
function H(m){return ps.filter(p=>p.slice(1).every((v,i)=>{const u=p[i],j=E.findIndex(([a,b])=>a===Math.min(u,v)&&b===Math.max(u,v));return Boolean(m>>j&1)===(u>v);})).length;}
let cnt=0;
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let m=0;m<64;m++)if(!(m>>i&1)&&!(m>>j&1)){
 if(new Set([m,m|1<<i,m|1<<j,m|1<<i|1<<j].map(score)).size===4){
  assert(E[i].every(v=>!E[j].includes(v)));cnt++;
 }
}
assert.equal(cnt,24);assert.deepEqual([0,2,16,18].map(H),[1,3,3,5]);
let states=[0n,1n,0n];
for(let k=0;k<22;k++){
 assert.equal(states[1]+states[2],(2n*4n**BigInt(k)+1n)/3n);
 if(k>0)assert.equal(((2n*4n**BigInt(k)+1n)/3n+(2n*4n**BigInt(k+5)+1n)/3n)%100n,34n);
 states=states.map((x,i)=>2n*x+states[(i+1)%3]+states[(i+2)%3]);
}
console.log('24 selector charts; 22 dyadic clock levels and decimal offsets');