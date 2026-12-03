"use strict";
const assert = require("node:assert/strict");
const F = [0, 1];
for (let j = 2; j <= 30; ++j) F[j] = F[j-1]+F[j-2];
const V = {2:"C",3:"CA",4:"CAB"};
function block(j) {return V[j] ?? (V[j]=block(j-1)+block(j-2));}
function color(n) {
  if (!n) return "C";
  let last=0;
  for(let j=30;j>=2;--j) if (n>=F[j]) {n-=F[j];last=j;}
  return last==2?"A":last==3?"B":"C";
}
const W=block(28);
for(let n=0;n<W.length;++n) assert.equal(W[n], color(n));
assert.equal(W.slice(0,17),"CABCACABCABCACABC");
assert.deepEqual([1,2,3,4,5,6,7,8,9].map(color),["A","B","C","A","C","A","B","C","A"]);
let a=1n,b=0n;
const coincidences=[];
for(let j=0;j<=80;++j) {
  if(j%2==0){
    const read=1n+a+2n*b, norm=2n+2n*a+b;
    if(read===norm) coincidences.push(j);
    if(j==4) assert.deepEqual([a+2n*b,2n*a+b,norm],[8n,7n,9n]);
  }
  [a,b]=[b,a+b];
}
assert.deepEqual(coincidences,[4]);
const mod=(x,m)=>(x%m+m)%m;
const units=[1,2,3,4], D=[1,2];
const signature=s=>s.slice().sort().join("");
assert.equal(new Set(units.map(a=>signature(D.map(d=>a*d%5)))).size,4);
const lengths=(a,b)=>{
  const seen=new Set(), cc=[];
  for(let x=0;x<5;++x) if(!seen.has(x)){
    let y=x,k=0;
    do{++k;seen.add(y);y=(a*y+b)%5}while(y!==x);
    cc.push(k);
  }
  return cc.sort((a,b)=>a-b).join(",");
};
const types=new Set;
for(const a of units) for(let b=0;b<5;++b)types.add(lengths(a,b));
assert.deepEqual([...types],["1,1,1,1,1","5","1,4","1,2,2"]);
const f=(x,t)=>x**5-5*x**3+5*x-t;
for (const [p,expected] of [[2,1],[3,1],[7,1],[11,0],[19,1],[211,5]]) {
  assert.equal(Array.from({length:p},(_,x)=>x).filter(x=>mod(f(x,3),p)===0).length,expected);
}
for(const [t,c] of [[3,3],[7,2]]) assert.equal(mod(f(c,t),5),0),assert.notEqual(mod(f(c,t),25),0);
console.log("Verified",W.length,"ABC positions, golden norm coincidence, affine cycle and tournament signatures, and sample Frobenius root counts.");
