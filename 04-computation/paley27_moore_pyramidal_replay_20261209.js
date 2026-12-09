'use strict';

const V=Array.from({length:27},(_,i)=>i);
const mod3=x=>(x%3+3)%3;
const digs=x=>[x%3,Math.floor(x/3)%3,Math.floor(x/9)%3];
const elt=p=>mod3(p[0])+3*mod3(p[1])+9*mod3(p[2]);
function add(x,y){const a=digs(x),b=digs(y);return elt(a.map((z,i)=>z+b[i]));}
function neg(x){return elt(digs(x).map(a=>-a));}
function sub(x,y){return add(x,neg(y));}
function mul(x,y){
 const a=digs(x),b=digs(y),r=[0,0,0,0,0];
 a.forEach((u,i)=>b.forEach((v,j)=>r[i+j]+=u*v));
 for(let i=4;i>=3;i--){r[i-2]+=r[i];r[i-3]+=r[i];}
 return elt(r);
}
function pow(x,k){let p=1;while(k--)p=mul(p,x);return p;}
function trace(x){return add(add(x,pow(x,3)),pow(x,9));}
const Q=new Set(V.slice(1).map(x=>mul(x,x)));
const E=(a,b)=>Q.has(sub(b,a));
const B=V.filter(b=>E(1,b)&&E(b,0));

function ok(x){if(!x)throw Error("certificate failure");}
function perms(a){return !a.length?[[]]:a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[x,...p]));}
ok(Q.size===13);
for(const x of V)ok((pow(x,13)===1)===Q.has(x));
for(const x of V)for(const y of V)if(E(x,y))ok(V.filter(z=>E(y,z)&&E(z,x)).length===7);
const U=B.filter(x=>trace(x)===2), W=B.filter(x=>trace(x)===1);
ok(B.length===7&&B.includes(2)&&U.length===3&&W.length===3);
ok(U.every(x=>E(2,x)&&W.every(y=>E(x,y))));
ok(W.every(x=>E(x,2)));
ok([U,W].every(A=>A.every(x=>A.filter(y=>E(x,y)).length===1)));
ok([U,W].every(A=>A.every(x=>A.includes(pow(x,3)))));
function cyc(A,k,adj){
 function go(p){
  if(p.length===k)return Number(adj(p.at(-1),p[0]));
  return A.filter(v=>v>p[0]&&!p.includes(v)&&adj(p.at(-1),v)).reduce((s,v)=>s+go([...p,v]),0);
 }
 return A.reduce((s,v)=>s+go([v]),0);
}
let cycB=[3,5,7].map(k=>cyc(B,k,E));
const hB=perms(B).filter(p=>p.every((x,i)=>i===0||E(p[i-1],x))).length;
let dB=99, winners=0;
for(let z=0;z<128;z++){
 const A=B.filter((_,i)=>(z>>i)&1);if(A.length!==3&&A.length!==4)continue;
 const d=A.reduce((s,x)=>s+B.filter(y=>!A.includes(y)&&E(y,x)).length,0);
 if(d<dB){dB=d;winners=0;}if(d===dB)winners++;
}
ok(dB===3);
const m5=x=>(x%5+5)%5;
const hs=Array.from({length:50},(_,i)=>i);
function edge(i,j){
 if(i>=25&&j<25)return edge(j,i);
 const u=Math.floor((i%25)/5),v=i%5,h=Math.floor((j%25)/5),w=j%5;
 if((i>=25)===(j>=25))return u===h&&[i<25?1:2,i<25?4:3].includes(m5(w-v));
 return w===m5(v+u*h);
}
for(const v of hs){
 ok(hs.filter(w=>edge(v,w)).length===7);
 for(const w of hs)if(v!==w)ok(hs.filter(u=>edge(v,u)&&edge(w,u)).length===Number(!edge(v,w)));
}
for(let i=0;i<5;i++)for(let j=0;j<5;j++){
 const S=hs.filter(x=>Math.floor(x/5)===i||Math.floor(x/5)===5+j);
 ok(S.every(x=>S.filter(y=>edge(x,y)).length===3));
}
const mod=(n,q)=>(n%q+q)%q;
const polygonalPyramid=(m,n)=>n*(n+1)*((m-2)*n+5-m)/6;
function vals(m,q){
 const S=new Set();for(let n=0;n<6*q;n++)S.add(mod(polygonalPyramid(m,n),q));return S;
}
function sums(S,T,q){let U=new Set();for(const x of S)for(const y of T)U.add((x+y)%q);return U;}
let localChecks=0;
for(let m=3;m<=60;m++)for(const [p,q] of [[2,8],[3,27],[5,25],[7,49],[11,121],[13,169],[17,17],[19,19],[23,23],[31,31]]){
 const S=vals(m,q), U=sums(S,S,q), W=sums(S,U,q);
 let s=p===2?1:p===3?(m%3!==2?1:m%9!==2?2:3):
 ((((m-2)%p===0)&&(p%4===3&&q>p))||p===7&&[1,6].includes(m%7))?3:2;
 ok(W.size===q);
 if(s===1)ok(S.size===q);if(s===2)ok(S.size<q&&U.size===q);if(s===3)ok(U.size<q);
 localChecks++;
}
const hsChart=[...Array(7)].map((_,i)=>[i,6]);
const S6=vals(6,7),M6=[...Array(7)].map((_,i)=>i).filter(i=>!sums(S6,S6,7).has(i));

const qGenerator=9; // theta^2, of order 13
const reps=Array.from({length:13},(_,i)=>pow(qGenerator,i));
ok(new Set(reps).size===13&&reps.every(x=>Q.has(x)));
const directionSteps=reps.flatMap((x,i)=>E(1,x)?[i]:[]);
const D=reps.flatMap((x,i)=>trace(x)===0?[i]:[]);
ok(D.length===4);
ok(new Set(D.flatMap(a=>D.filter(b=>a!==b).map(b=>(a-b+13)%13))).size===12);
const K=perms(B).filter(p=>p.every((x,i)=>i===0||E(p[i-1],x))).length;
ok(K===1+2*(11+27+9)+4);

const result={thirdVertices:B,U,W,cycleCounts:cycB,hB,dB,winners,localChecks,hexagonalPyramidImage:[...S6].sort(),hexagonalPyramidMisses:M6,directionSteps,singerDifferenceSet:D};
if(typeof console!=="undefined") console.log(JSON.stringify(result));