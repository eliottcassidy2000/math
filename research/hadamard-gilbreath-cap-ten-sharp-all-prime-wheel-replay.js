#!/usr/bin/env node
"use strict";
function solve(H=10) {
const W=1155,K=H+1,ps=[3,5,7,11];
const good=Uint8Array.from({length:W},(_,i)=>+ps.every(p=>i%p));
const unit=x=>good[(x%W+W)%W],D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c));
const key=(w,a,b,c)=>((w*K+a)*K+b)*K+c;
const adj=(w,a,b,c)=>{const q=[],old=D(a,b,c);for(let h=1;h<=H;h++){let ww=(w+h)%W,yy=D(b,c,h);if(good[ww]&&yy!==old&&yy%3===old%3)q.push(h);}return q;};
const memo=new Int16Array(W*K**3);memo.fill(-2);
function depth(w,a,b,c){let k=key(w,a,b,c);if(memo[k]>=0)return memo[k];if(memo[k]===-1)throw Error("cycle");memo[k]=-1;let z=0;for(const h of adj(w,a,b,c))z=Math.max(z,1+depth((w+h)%W,b,c,h));return memo[k]=z;}
let starts=[[],[],[]];for(let w=0;w<W;w++)if(unit(w))for(let a=1;a<=H;a++)for(let b=1;b<=H;b++)for(let c=1;c<=H;c++)if(unit(w-c)&&unit(w-c-b)&&unit(w-c-b-a))starts[D(a,b,c)%3].push([w,a,b,c,depth(w,a,b,c)]);
const prime=n=>n>=2&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d);
return starts.map(A=>{
const M=A.reduce((m,o)=>Math.max(m,o[4]),0),audit=[];
for(let L=M;L>=0;L--){
const checks=Array.from({length:L+5},(_,i)=>i).filter(p=>p>11&&prime(p));
let leaf=0,valid=0,span=Infinity,best=new Set(),prefixReject=0;
const word=[],offsets=[];
function dig(w,a,b,c,k) {
if(k===0){
leaf++; for(const p of checks)if(new Set(offsets.map(x=>x%p)).size===p)return;
valid++;let S=2*offsets.at(-1);
if(S<span){span=S;best.clear();} if(S===span)best.add(word.join(","));
return;}
for(const h of adj(w,a,b,c)) {const ww=(w+h)%W;if(depth(ww,b,c,h)<k-1)continue;word.push(h);offsets.push(offsets.at(-1)+h);dig(ww,b,c,h,k-1);offsets.pop();word.pop();}
}
for(const [w,a,b,c,n] of A)if(n>=L){word.splice(0,word.length,a,b,c);offsets.splice(0,offsets.length,0,a,a+b,a+b+c);dig(w,a,b,c,L);}
audit.push([L,leaf,valid]);if(valid)return {L,span,best:[...best],audit};
}
});
}
const result=solve(10);
const assert=require("node:assert/strict");
assert.deepEqual(result.map(a=>[a.L,a.span]),[[45,590],[19,308],[6,62]]);
assert.deepEqual(result[0].audit.map(a=>a[1]),[4,16,42,74,130,174,272,360,498,616,742]);
assert.deepEqual(result[0].audit.map(a=>a[2]),[0,0,0,0,0,0,0,0,0,0,4]);
console.log(JSON.stringify(result,null,2));
