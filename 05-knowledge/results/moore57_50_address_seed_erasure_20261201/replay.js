"use strict";
const assert=require("node:assert/strict");
const n=50, mod=x=>(x%5+5)%5;
function h(a,b){
 if(a===b)return 0;
 if(a>=25&&b<25)[a,b]=[b,a];
 const i=Math.floor((a%25)/5),j=Math.floor((b%25)/5),x=a%5,y=b%5;
 if(a<25&&b>=25)return +(mod(y-x-i*j)===0);
 return +(i===j&&(a<25?[1,4]:[2,3]).includes(mod(y-x)));
}
const H=Array.from({length:n},(_,a)=>Array.from({length:n},(_,b)=>h(a,b)));
for(let a=0;a<n;a++)for(let b=0;b<n;b++)assert.equal(H[a].reduce((s,x,i)=>s+x*H[b][i],0),a===b?7:1-H[a][b]);
const cases={};
function shadow(D){
 const keep=Array.from({length:n},(_,i)=>i).filter(i=>!D.includes(i));
 const sets=D.map(a=>keep.filter(b=>H[a][b]));
 let e=0;
 for(let i=0;i<keep.length;i++)for(let j=i+1;j<keep.length;j++){
  const a=keep[i],b=keep[j];
  const A=+sets.some(s=>s.includes(a)&&s.includes(b));
  assert.equal(A,D.reduce((s,h)=>s+H[a][h]*H[b][h],0));
  e+=A;
 }
 return {sets,e};
}
for(let a=0;a<n;a++) {
 const g=shadow([a]);assert.equal(g.e,21);assert.equal(g.sets[0].length,7);
 for(let b=a+1;b<n;b++){
  const g=shadow([a,b]);
  const i=g.sets[0].filter(x=>g.sets[1].includes(x)).length;
  assert.equal(i,1-H[a][b]);
  assert.equal(g.sets[0].length,7-H[a][b]);assert.equal(g.sets[1].length,7-H[a][b]);
  const key=g.sets[0].length+":"+i+":"+g.e;cases[key]=(cases[key]||0)+1;
 }
}
assert.deepEqual(cases,{"6:0:30":175,"7:1:42":1050});
const labels=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)labels.push([i,j]);
const B=Array.from({length:50},(_,i)=>Array.from({length:50},(_,j)=>
 i===j?2:Math.floor(i/10)!==Math.floor(j/10)?1:labels[i%10].every(v=>!labels[j%10].includes(v))?5:0));
for(let i=0;i<50;i++){
 assert.equal(B[i].filter(x=>x>0).length,44);
 assert.equal(B[i].reduce((a,b)=>a+b),57);
 for(let j=0;j<50;j++)
  assert.equal(B[i][j]+B[i].reduce((s,z,k)=>s+z*B[k][j],0),56*Number(i===j)+65);
}
const Q=[[7,50,0],[1,42,14],[0,50,7]], w=[50,2500,700];
for(let a=0;a<3;a++)for(let b=0;b<3;b++){
 assert.equal(Q[a][b]+Q[a].reduce((s,x,i)=>s+x*Q[i][b],0),56*Number(a===b)+w[b]);
 assert.equal(w[a]*Q[a][b],w[b]*Q[b][a]);
}
assert.equal(w[2]/14,50);
console.log({deletionShadowProfiles:cases,headAddressSupport:44,equitableLayers:w,remoteQ:Q});

const small=Array.from({length:10},(_,i)=>i<5?i:i+20); 
for(let a=0;a<50;a++){
 const deg=small.reduce((s,b)=>s+H[a][b],0);
 assert.equal(deg,small.includes(a)?3:1);
}
console.log("A Petersen packet in Hoffman–Singleton has 40 private vertices, no remote ones.");
