'use strict';
const assert=require('node:assert/strict');
const R=n=>Array.from({length:n},(_,i)=>i), mod=(a,n)=>(a%n+n)%n;
const N=16;
function orbits(X,F){const seen=new Set(),L=[];for(const x of X)if(!seen.has(x)){const V=[];let p=x;do{V.push(p);seen.add(p);p=F(p);}while(p!==x);L.push(V);}return L;}
function cut(c,k){return R(5).reduce((z,i)=>z|((((c>>i)&1)^(Math.floor(k*i/5)&1))<<(k*i%5)),0);}
function H(c){const b=R(5).map(i=>c>>i&1);let count=0;
 function f(S,i){if(S===31){count++;return;}for(let j=0;j<5;j++)if(!(S>>j&1)&&(i<0||((i<j)!==Boolean(b[i]^b[j]))))f(S|1<<j,j);}
 f(0,-1);return count;
}
for(const c of R(16).map(i=>2*i))for(const k of [1,3,7,9])for(const l of [1,3,7,9])
 assert.equal(cut(cut(c,k),l),cut(c,k*l%10));
const C=orbits(R(16).map(i=>2*i),c=>cut(c,3));
assert.deepEqual(C.map(q=>q.map(H)),[[1,11,1,11],[9,9,9,9],[11,1,11,1],[11,1],[15],[9]]);
assert.deepEqual(orbits(R(16),x=>3*x%16).map(q=>q.length).sort(),[1,1,2,2,2,4,4]);
for(let d=2;d<=8;d++)for(const e of [-1,1])assert.deepEqual(orbits(R(2**d),x=>mod(3*x+e,2**d)).map(q=>q.length),[2**(d-1),2**(d-1)]);
for(let d=2;d<=6;d++){
 const n=2**d;let RX=0,AX=0;
 const row=[0,0,0,0],alt=[0,0,0,0];
 for(let a=1;a<n;a++){
  const K=R(n).filter(y=>a*y%n===0);
  function weight(L){const S=new Set();for(const x of L)for(const y of K)if(x||y){
   const s=x*n+y,t=mod(-x,n)*n+mod(-y,n);
   S.add(Math.min(s,t));
  }return S.size;}
  const a1=weight([0,n/2]),a2=weight(K);
  RX+=a1;AX+=a2;
  if(d===4){const v=Math.log2(K.length);row[v]+=a1;alt[v]+=a2;}
 }
 assert.equal(RX,(d+1)*2**(d-1)-1);
 assert.equal(AX,2**(2*d-2)-1);
 if(d===4){assert.deepEqual(row,[8,12,10,9]);assert.deepEqual(alt,[0,12,18,33]);}
}
const G1=R(8).map(i=>R(8).reduce((s,j)=>s+((i<5&&j<5)?0:1<<j),0));
const G2=R(8).map(i=>(255<<i)&255);G2[6]^=G2[1];
const pop=x=>x?1+pop(x&(x-1)):0;
function rank(rows){let B=Array(8).fill(0),z=0;for(let x of rows)for(let j=7;j>=0;j--)if(x>>j&1){if(B[j])x^=B[j];else{B[j]=x;z++;break;}}return z;}
assert.deepEqual([G1,G2].map(G=>[G.reduce((z,w)=>z+pop(w),0),rank(G)]),[[39,2],[39,8]]);
function choose(n,k){let a=1n,b=1n;for(let j=0;j<k;j++){a*=2n**BigInt(n)-2n**BigInt(j);b*=2n**BigInt(k)-2n**BigInt(j);}return a/b;}
const gl=n=>R(n).map(i=>2n**BigInt(n)-2n**BigInt(i)).reduce((a,b)=>a*b,1n);
const sp=r=>R(r).map(i=>2n**BigInt(2*(i+1))-1n).reduce((a,b)=>a*b,2n**BigInt(r*r));
assert.deepEqual(R(5).map(i=>Number(choose(8,2*i)*gl(2*i)/sp(i))),[1,10795,5622036,149920960,112881664]);
for(let a=0;a<=4;a++){
 const m=5*3**a;
 const T=R(m).map(x=>{let k=0;while(x%(3**a)){x=3*x%m;k++;}return k;});
 assert.deepEqual(R(a+1).map(i=>T.filter(k=>k===i).length),R(a+1).map(i=>i?10*3**(i-1):5));
 for(const x of R(m))for(const e of [-1,1])assert.equal(mod(2*(3*x+e)+e,m),mod(3*(2*x+e),m));
}
console.log('golden orbits',C.map(q=>[q,q.map(H)]));
console.log('verified dyadic orbit weights 39/63, same-mass rank contrast, and ternary five-root lift');
