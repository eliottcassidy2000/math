"use strict";
const assert=require("node:assert/strict");
const {prep,decode}=require("../chanpak_crossing_switch_wheel_20261128/replay.js");
const mod=(a,m)=>(a%m+m)%m;
function val(a){let j=0n;while(a%2n===0n){a/=2n;j++;}return j;}
function prime(n){for(let i=2n;i*i<=n;i++)if(n%i===0n)return false;return n>=2n;}
function label(n){let p=3n;for(;;p++)if(prime(p)&&n%p!==0n)return p;}
const first=[32n,96n,288n,864n,544n,608n,800n,352n];
for(let s=3n;s<=10n;s++){
 const k=s,Q=2n**(k+s);let delta=2n**k,p=0n;
 do{
   if(s===5n) assert.equal(delta,first[Number(p)]);
   let v=mod(3n*delta,Q);
   for(const sign of [-1n,1n])assert.equal(mod((delta+sign)**3n,Q),mod(v+sign,Q));
   assert.equal(val(6n*delta*delta),2n*k+1n);
   delta=v;p++;
 }while(delta!==2n**k);
 assert.equal(p,2n**(s-2n));
}
function request(mid,p,q){
 if(p!==3n&&q!==3n)return null;
 let R=mid-1n,M=1024n;
 for(let z=3n;z<=(p>q?p:q);z+=2n)if(prime(z)){
   const t=p===q?-1n:p>q?(z<p?0n:1n):(z<q?-2n:-1n);
   while(mod(R-t,z)!==0n)R+=M;
   M*=z;
 }
 return {R,M};
}
const store=new Map();
const wheel=M=>{if(!store.has(M))store.set(M,prep(M));return store.get(M);};
function make(parent,mid,p,q){
 const {R,M}=request(mid,p,q);
 const N=parent**3n,C=wheel(M);
 assert(N>=C.P**6n);
 const L=decode(N,M,R,C).h;
 assert(parent**3n<L&&L+3n<(parent+1n)**3n);
 assert.equal(mod(L,1024n),mid-1n);
 assert.equal(label(L),p);assert.equal(label(L+2n),q);
 return L;
}
for(const p of [5n,7n,11n])for(const q of [5n,7n,11n])assert.equal(request(32n,p,q),null);
const sizes=[3n,5n,7n].flatMap(p=>[wheel(request(32n,p,3n).M).K,wheel(request(32n,3n,p).M).K]);
const N=2n**BigInt(Math.max(2*Math.max(...sizes)+50,6*wheel(3072n).K+1));
const rc=request(32n,3n,3n),root=decode(N,rc.M,rc.R,wheel(rc.M)).h;
let parent=root;
const schedule=[[3n,3n],[5n,3n],[3n,5n],[7n,3n],[3n,7n],[3n,3n],[5n,3n],[3n,5n]];
let cases=0;
for(let j=0;j<8;j++){
 const mid=first[(j+1)%8], L=make(root,mid,...schedule[j]);
 // Phase functions can each be tested at the same absolute scale.
 assert.equal(mod((mid-1n)**3n,1024n),first[(j+2)%8]-1n);
 cases++;
}
for(let j=1;j<=2;j++){
 const L=make(parent,first[j],...schedule[j]);
 const sameSign=L+(mod(parent,32n)===1n?2n:0n);
 assert.equal(mod(sameSign,1024n),mod(parent**3n,1024n));
 parent=L+(j%2===1?2n:0n); // exercise switching the marked sign
}
console.log({periods:8,rejected:9,phaseShells:cases,nestedDepth:2,rootBits:root.toString(2).length});
