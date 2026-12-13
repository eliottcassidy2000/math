#!/usr/bin/env node
const {deepEqual,ok}=require('node:assert/strict');
const sq=n=>Number.isInteger(Math.sqrt(n));
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}
const B=Array.from({length:98},(_,i)=>i).filter(prime), M=B.at(-1);
const C=(A,x)=>A.filter(a=>a!==x&&sq(a+x));
const I=B.filter(x=>!C(B,x).length);
deepEqual(I,[37,43,67]);
const checks=I.map(a=>{
  const xs=[];for(let x=M+1;x<=863;x++)if(sq(x+a))xs.push(x);
  const one=x=>C(B,x).length===1, p=xs.find(prime);
  return [xs[0],C(B,xs[0]),xs.find(one),p,C(B,p),xs.find(x=>one(x)&&prime(x))];
});
deepEqual(checks,[[107,[37,89],132,107,[37,89],863],[101,[43],101,101,[43],101],[102,[19,67],129,257,[67],257]]);
const exits=checks.map(x=>x.at(-1));ok(exits.every(x=>!C(exits,x).length));
let tests=0;
for(const A of [B,Array.from({length:30},(_,i)=>3*i+1),[1,2,3,4,101,245,429]]){
  const m=A.at(-1);
  for(const a of A)for(const b of A)if(a<b){
    const D=b-a,pairs=[],physical=[];
    for(let u=1;u*u<D;u++)if(D%u===0&&(D/u-u)%2===0){
      const x=((D/u-u)/2)**2-a;if(m<x&&x<=m*m)pairs.push(x);
    }
    for(let k=Math.floor(Math.sqrt(m+a))+1;k*k-a<=m*m;k++)if(sq(k*k-a+b))physical.push(k*k-a);
    deepEqual(pairs.sort((a,b)=>a-b),physical);tests++;
  }
}
deepEqual(tests,756);
console.log({tests,checks,exits});
