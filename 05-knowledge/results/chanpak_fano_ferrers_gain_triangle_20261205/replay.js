// Run with node replay.js. Every partition comparison uses exact integers.
"use strict";

const Q=10000000000000000000n, lo=6180339887498948482n, hi=lo+1n;
if(!(lo*lo+lo*Q<Q*Q&&hi*hi+hi*Q>Q*Q))throw Error("bad bracket");
const floor=(a,b)=>{const u=a/b;return a%b<0n?u-1n:u}
function sg(p,q){
 const a=p*Q+q*lo,b=p*Q+q*hi;if(a>0n&&b>0n)return 1;if(a<0n&&b<0n)return -1;if(!p&&!q)return 0;throw Error("uncertified sign");
}
const roster=[[4n,23n],[6n,23n],[6n,25n]],cuts=[[0n,0n],[24n,0n]];
for(const [a,b] of roster)for(const c of [b+1n,b+2n])for(let h=0n;h<=60n;h++){
 const p=h*(12n/a), q=-c*(12n/a);
 if(sg(p,q)>0&&sg(p-24n,q)<0)cuts.push([p,q]);
}
cuts.sort(([a,b],[c,d])=>sg(a-c,b-d));
const sums=Object.fromEntries(["all","CL","CU","LU","triple"].map(x=>[x,[0n,0n]]));
const labels=new Set();
for(let i=1;i<cuts.length;i++){
 const [p,q]=cuts[i-1],[r,s]=cuts[i];
 const L=roster.map(([a,b])=>[b+1n,b+2n].map(c=>{
  const U=2n*a*(p+r),V=2n*a*(q+s)+48n*c;
  const u=floor(U*Q+V*lo,48n*Q),v=floor(U*Q+V*hi,48n*Q);if(u!==v)throw Error("uncertified floor");return u;
 }));
 const lab=L.map(([u,v])=>String(u%2n)+String(1n+u-v)),[a,b,c]=lab;labels.add(lab.join(","));
 const tag=(a===b&&b===c)?"triple":(a===b)?"CL":(a===c)?"CU":(b===c)?"LU":"all";
 sums[tag][0]+=r-p;sums[tag][1]+=s-q;
}

const assert=require('node:assert/strict');
assert.equal(cuts.length,66);
assert.equal(labels.size,30);
assert.deepEqual(sums, {all:[68n,-92n],CL:[4n,4n],CU:[-48n,88n],LU:[0n,0n],triple:[0n,0n]});
const co=[["562786876386539","562786864026660","566097387399180","566097362288640","562780410568740","562780385556480","566097387448320","566097362288640"],["844180314579797","844180296039990","849146081098770","849146043432960","844170615853110","844170578334720","849146081172480","849146043432960"],["844180314579799","844180296039990","849146081098770","849146043432960","844170615853110","844170578334720","849146081172480","849146043432960"]].map(a=>a.map(BigInt));
function sq(n){if(n<2n)return n; let x=1n<<BigInt(Math.ceil(n.toString(2).length/2)); for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
const L=n=>(sq(5n*n*n)-n)/2n;
function V(n){let d=(1n+L(n+1n)-L(n+2n))&1n,q=(n+L(n+1n))&1n;return Number((q<<2n)|(((n+d)&1n)<<1n)|((q+d)&1n))}
function hp(i,k,l,t){const q=[(1n<<BigInt(k-1))-1n,(1n<<BigInt(l-1))-1n,(1n<<BigInt(t-9))-1n];return co[i].reduce((a,b,j)=>a+b*q.reduce((p,x,k)=>p*(j>>k&1?x:1n),1n),0n)}

const str=n=>V(n).toString(2).padStart(3,"0");
const f=(k,l,t)=>[0,1,2].map(i=>str(hp(i,k,l,t)));
assert.deepEqual(f(1,1,9),["001","010","111"]);
assert.deepEqual(f(1,2,10),["111","111","010"]);
assert.deepEqual(f(1,2,9),["001","100","001"]);
assert.deepEqual([35n,41n,43n].map(str),["100","010","001"]);
assert.deepEqual([63n,83n,85n].map(str),["010","010","001"]);
let word='C';while(word.length<20000)word=word.replace(/[ABC]/g,c=>c==='A'?'B':'CA');
let sig=0;
for(let j=0;j<word.length;j++){assert.equal(V(BigInt(j)),sig);sig^=4>>'ABC'.indexOf(word[j]);}
console.log("Exact partition, fork witnesses and physical word replay passed.");
