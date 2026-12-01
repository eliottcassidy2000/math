'use strict';
const assert=require('node:assert/strict');
function C(n,d){if(n<d)return 0n;let c=1n;for(let j=1;j<=d;j++)c=c*BigInt(n-j+1)/BigInt(j);return c;}
const mod=(x,p)=>((x%p)+p)%p;
function regular(d,p){
 let P=1;while(P*p<=d)P*=p;
 const e=Math.floor(d/P),b=d%P,ret=new Set();
 for(let r=b;r<P;r++){
  const a=Number(C(r,b)%BigInt(p));if(!a)continue;
  for(let u=0;u<p;u++){
   let derivative=0;
   for(let j=0;j<e;j++){let z=1;for(let i=0;i<e;i++)if(i!==j)z=mod(z*(u-i),p);derivative=mod(derivative+z,p);}
   if(derivative)ret.add((a*Number(C(u,e)%BigInt(p)))%p);
  }
 }
 return [P,ret];
}
function image(d,p,t){
 const [P]=regular(d,p),M=p**t;
 return new Set(Array.from({length:P*M},(_,x)=>Number(C(x,d)%BigInt(M))));
}
const sorted=(a)=>[...a].sort((x,y)=>x-y);
const primes=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59];
for(const d of [7,57]){
 for(const p of primes.filter(p=>d===57||p<=11)){
  const [P,R]=regular(d,p);
  const I=image(d,p,1);
  if(p===3){
   assert.equal(I.size,3); assert(R.has(0));
   if(d===7)assert.deepEqual([0,1,2,3,4,5,6,7,8].filter(x=>!image(d,p,2).has(x)),[2,4,5,7]);
   else {assert.equal(image(d,p,2).size,9); const J=image(d,p,3);assert.deepEqual(Array.from({length:27},(_,x)=>x).filter(x=>!J.has(x)),[5,22]);}
  }else if(p===59){
   assert.deepEqual(sorted(R),[0,1,58]);assert.deepEqual(sorted(I),[0,1,58]);
  }else if(p===19||d===7&&p===11){
   const sum=new Set();for(const r of R)for(const i of I)sum.add((r+i)%p);
   assert.equal(sum.size,p);assert(I.size<p);
   if(p===19){assert.equal(R.size,13);assert.deepEqual(sorted(R),sorted(I));}
   else{assert.deepEqual(sorted(I),[0,1,3,8,10]);assert.deepEqual(sorted(R),[0,3,8]);}
  }else assert.equal(R.size,p);
 }
}
const power=[],fib=[];let x=1,f=0,g=1;
for(let i=0;i<58;i++){
 if(x===29||x===30)power.push(i);
 if(f===29||f===30)fib.push(i);
 x=2*x%59;[f,g]=[g,(f+g)%59];
 if(i<57){assert.notEqual(x,1);assert(!(f===0&&g===1));}
}
assert.equal(x,1);assert.deepEqual([f,g],[0,1]);
assert.deepEqual(power,[28,57]);assert.deepEqual(fib,[11,26,32,47]);
console.log({power,fib,status:'local chart and exceptional image checks passed'});

function modularOrder(d,p,t){
 const M=p**t, items=[...image(d,p,t)], B=BigInt(M), all=(1n<<B)-1n;
 let found=1n,k=0;
 while(found!==all){
  let more=0n;
  for(const a of items){const s=BigInt(a);more|=((found<<s)&all)|(found>>(B-s));}
  assert.notEqual(more,found);
  found=more;k++;
 }
 return k;
}
for(const p of [5,7,11,59])for(const t of [1,2]){
 assert.equal(modularOrder(p-3,p,t),Math.ceil(p/3));
 assert.equal(modularOrder(p-2,p,t),(p-1)/2);
 assert.equal(modularOrder(p-1,p,t),t===1?p-1:p);
}
console.log('three rows below each selected prime checked modulo p and p^2');
