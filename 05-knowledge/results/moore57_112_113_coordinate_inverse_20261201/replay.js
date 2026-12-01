"use strict";
const assert=require("node:assert/strict");
const n=50, mod=x=>(x%5+5)%5;
function edge(a,b){
 if(a===b)return false;if(a>=25&&b<25)[a,b]=[b,a];
 const i=Math.floor(a%25/5),j=Math.floor(b%25/5),x=a%5,y=b%5;
 if(a<25&&b>=25)return mod(y-x-i*j)===0;
 return i===j&&(a<25?[1,4]:[2,3]).includes(mod(y-x));
}
const N=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>j).filter(j=>edge(i,j)));
const bit=i=>1n<<BigInt(i), mask=S=>S.reduce((x,j)=>x|bit(j),0n);
const A=N.map(mask), P=A.map((v,i)=>v^bit(i)^((1n<<50n)-1n));
function lead(v){const hi=Number(v>>32n);return hi?63-Math.clz32(hi):31-Math.clz32(Number(v));}
function reduce(x,B){while(x){const i=lead(x);if(!B[i])return x;x^=B[i];}return 0n;}
function basis(J,T){const B=[];let k=0;for(const j of J){const x=reduce(T[j],B);if(x){B[lead(x)]=x;k++;}}return [B,k];}
const cap=[],seen=new Uint8Array(n);let total=0;
function search(start){
 if(cap.length===6){
  const Y=N.flatMap((_,j)=>seen[j]===1?[j]:[]), u=new Set(Y);
  assert.equal(Y.length,12);assert.equal(basis(Y,A)[1],12);
  const [B,k]=basis(Y,P);assert.equal(k,11);
  const z=N.flatMap((_,j)=>!u.has(j)&&!reduce(P[j],B)?[j]:[]);
  assert.equal(z.length,1);
  const leaves=N.flatMap((L,j)=>!cap.includes(j)&&seen[j]===0&&L.every(v=>seen[v]<2)?[j]:[]);
  assert.equal(leaves.length,2);
  assert(leaves.every(x=>edge(x,z[0])));
  assert.equal(A[leaves[0]]^A[leaves[1]],mask(Y));
  assert(Y.every(x=>N[x].filter(q=>u.has(q)).length===1));
  total++;return;
 }
 for(let i=start;i<n;i++)if(seen[i]===0&&N[i].every(j=>seen[j]<2)){
  cap.push(i);for(const j of N[i])seen[j]++;
  search(i+1);cap.pop();for(const j of N[i])seen[j]--;
 }
}
search(0);assert.equal(total,21000);
const columns=Array.from({length:4},(_,i)=>Array.from({length:15},(_,a)=>a+1).filter(x=>i!==0||![1,2,3,4].includes(x))).flat();
function dot(a,b){let c=a&b,v=0;while(c){v^=1;c&=c-1;}return v;}
assert.equal(columns.length,56);
assert.equal(Math.min(...Array.from({length:15},(_,a)=>columns.reduce((s,v)=>s+dot(v,a+1),0))),29);
assert.equal(113**2-112**2,15**2);
console.log({HoffmanSingletonCaps:total,uniqueExtraCoordinate:true,hiddenRankBound:4,distanceOnlySharp:true});
