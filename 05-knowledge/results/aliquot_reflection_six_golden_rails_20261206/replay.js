'use strict';
const assert=require('node:assert/strict');
const R=n=>Array.from({length:n},(_,i)=>i), mod=(a,n)=>(a%n+n)%n;
const sig4=x=>mod(x,4)===1?1:-1;
const bit=x=>[1,7].includes(mod(x,8))?1:-1;
const chi=x=>mod(x,5)===0?0:[1,4].includes(mod(x,5))?1:-1;
const h=x=>sig4(x)*bit(x), k=x=>sig4(x)*chi(x);
const X=R(40).filter(x=>x&1), O=[],seen=new Set();
for(const m of X)if(!seen.has(m)){let A=[],i=m;do{
 assert.equal(h(i),h(m));assert.equal(k(i),k(m));
 const s=-sig4(i),e=(i+s)/4;
 assert.equal(+!(e%2),+(bit(i)===1));assert.equal(bit(3*i),-bit(i));assert.equal(sig4(3*i),-sig4(i));
 A.push(i);seen.add(i);i=mod(3*i,40);
 }while(i!==m);
 O.push([h(m),k(m),A]);
}
assert.deepEqual(O,[[1,1,[1,3,9,27]],[-1,0,[5,15]],[-1,1,[7,21,23,29]],[1,-1,[11,33,19,17]],[-1,-1,[13,39,37,31]],[1,0,[25,35]]]);
assert.equal(X.filter(x=>h(x)===1).length,10);
const lift=(u,v,x)=>X.find(y=>y%8===mod((chi(u)===1?1:3)*x,8)&&y%5===mod(u*x+v,5));
for(const x of X){
 const S=new Set();
 for(let u=1;u<5;u++)for(let v=0;v<5;v++){
   const y=lift(u,v,x);S.add(y);assert.equal(h(y),h(x));
   for(let a=1;a<5;a++)for(let b=0;b<5;b++)assert.equal(lift(a,b,y),lift(mod(a*u,5),mod(a*v+b,5),x));
 }
 assert.equal(S.size,10);
}
const pairs=R(20).filter(n=>![1,4].includes(n%5));
for(const n of pairs){
 const L=6*n-1,U=6*n+1,same=h(L)===h(U)&&k(L)===k(U);
 assert.equal(same,Boolean((n&1)&&[2,3].includes(n%5)));
 if(same) assert.equal(n%5===2?mod(3*L-U,40):mod(3*U-L,40),0);
}
const s=n=>R(n-1).map(i=>i+1).filter(i=>n%i===0).reduce((a,b)=>a+b,0);
const prime=n=>n>1&&R(Math.floor(Math.sqrt(n))+1).slice(2).every(i=>n%i);
assert.deepEqual(R(10).slice(1).map(a=>{const N=5*2**a,C=2*N-s(N),L=C-1,U=C+1;
 assert.equal(C,3*2**a+6);return prime(L)&&prime(U)?a:0;}).filter(Boolean),[1,2,3,5,6]);
assert.deepEqual([1541%23,2**11%23,101%40,103%40,1541%40,1543%40],[0,1,21,23,21,23]);
const F=x=>{let y=3*x-1;while(y%2===0)y/=2;return y;};
for(const cycle of [[1],[5,7],[17,25,37,55,41,61,91]])assert(cycle.every((v,i)=>F(v)===cycle[(i+1)%cycle.length]));
console.log(O,'local candidate classes',pairs,'same-clock classes',pairs.filter(n=>(n&1)&&[2,3].includes(n%5)));

for(let j=1;j<=4;j++){
 const q=5**j,t=4*5**(j-1),M=8*q, S=R(M).filter(x=>x&1), V=new Set();
 let nc=0;
 for(const x of S)if(!V.has(x)){
  let y=x;do{V.add(y);y=mod(3*y,M);}while(x!==y);nc++;}
 assert.equal(nc,4*j+2);
 let z=1, a1=[],a2=[];
 for(let a=1;a<=t;a++){const n=z+1;if((3*n-1)%q===0)a1.push(a%t);if((3*n+1)%q===0)a2.push(a%t);z=2*z%q;}
 assert.deepEqual(a1,[[1],[5],[45],[145]][j-1]);
 assert.deepEqual(a2,[mod(a1[0]+1,t)]);
}
