"use strict";
const assert=(x,m)=>{if(!x)throw Error(m);};
const add=(A,B)=>Array.from({length:Math.max(A.length,B.length)},(_,i)=>(A[i]??0n)+(B[i]??0n));
const scale=(A,b)=>A.map(a=>a*b);
const mul=(A,B)=>A.reduce((S,a,i)=>add(S,[...Array(i).fill(0n),...scale(B,a)]),[]);
const derivative=A=>A.slice(1).map((a,i)=>a*BigInt(i+1));
const eq=(A,B)=>add(A,scale(B,-1n)).every(a=>a===0n);
const product=L=>L.reduce(mul,[1n]);
const factors=(xs,es)=>product(xs.flatMap((x,i)=>Array.from({length:es[i]},()=>[-BigInt(x),1n])));
function certificate(g,a){return eq(add(scale(mul(g,derivative(a)),2n),scale(mul(derivative(g),a),-1n)),scale(g,2n));}
const g=factors([-1,1],[3,3]),a=[0n,1n,0n,-1n];
assert(certificate(g,a),"two-ended reciprocal quadratic control");
for(const m of [1,3,4,5,6,7,8]) {
 const f=factors([0],[m]);
 assert(eq(add(scale(mul(f,derivative([0n,2n])),2n),scale(mul(derivative(f),[0n,2n]),-1n)),scale(f,2n*BigInt(2-m))),"one-pole formula");
}
assert(!certificate(factors([0],[2]),[0n,1n]),"double-pole residue");
// For the exact order-two gap test, count polynomial unknowns after imposing rad(g)|a.
const control=[[1,1],[1,2],[2,2],[3,3],[1,5],[1,1,4]].map(ks=>{
 const m=ks.reduce((a,b)=>a+b),r=ks.length;
 return [ks,Math.max(1,Math.floor(m/2))-r+1];
});
assert(control.map(x=>x[1]).join()==="0,0,1,2,2,1","finite degree bounds");
console.log(JSON.stringify({twoEndedCertificate:a.map(String),degreeWindows:control}));
