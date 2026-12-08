"use strict";
const ck=(x,msg)=>{if(!x)throw Error(msg)};
const range=n=>Array.from({length:n},(_,i)=>i);
const lo=BigInt(641),hi=BigInt(6700417),F=2n**32n+1n;
const prime=n=>{for(let a=2n;a*a<=n;a++)if(n%a===0n)return false;return n>=2n};
ck(lo*hi===F&&prime(lo)&&prime(hi),"F5 factorization");
const A=[100,77,152,81,99,142,164,27];
const arc=(a,b)=>Boolean(A[a]>>b&1);
for(const i of range(8))for(const j of range(8))ck(i===j?!arc(i,j):arc(i,j)!==arc(j,i),"tournament");
function strong(n,arc){for(const i of range(n)){const seen=new Set([i]),q=[i];for(const a of q)for(const b of range(n))if(!seen.has(b)&&arc(a,b)){seen.add(b);q.push(b)}if(q.length!==n)return false}return true}
let h=0n;
function visit(words,left){if(!left.length){h++;return}for(const b of left)if(!words.length||arc(words.at(-1),b))visit([...words,b],left.filter(a=>a!==b));}
visit([],range(8));ck(h===lo&&strong(8,arc),"641");
const n=24, U=new Set([0,3,4,7,8,11,12,15,16,18,20,22]),B=(a,b)=>a===n?U.has(b):b===n?!U.has(a):a<b;
let above=0n,touch=0n,end=0n;
if(U.has(0))end++;
if(!U.has(n-1))end++;
for(const i of range(n))if(!U.has(i))for(const j of U){
 if(i===j-1)touch++;
 if(i>j)above+=2n**BigInt(i-j-1);
}
ck(above+touch+end===hi&&strong(25,B),"6700417");
for(const q of [lo,hi])ck(2n**32n%q===q-1n&&2n**64n%q===1n,"order-64 clock");
console.log({factor1:String(h),factor2:String(above+touch+end),endpointTerms:[above,touch,end].map(String),splitOrder:33,strongOrder:34,commonOrder:34});
