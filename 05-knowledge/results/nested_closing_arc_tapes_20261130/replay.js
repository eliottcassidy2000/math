'use strict';
const A=require('node:assert/strict');
const R=n=>Array.from({length:n},(_,i)=>i);
const key=(x,y)=>x<y?x+','+y:y+','+x;
function put(M,x,y){const k=key(x,y);if(M.has(k))A.equal(M.get(k),x);M.set(k,x);}
function wheel(r){
 let M=new Map(),h=0,v=(i,a)=>3*i+(a+3)%3; // ring labels 1..r grow, hub 0 stays fixed
 for(let i=0;i<=r;i++)for(let a=0;a<3;a++)put(M,v(i,a),v(i,a+1));
 for(let i=0;i<r;i++){
  let [s,t]=i%2?[1+(i+1)%r,i+1]:[i+1,1+(i+1)%r];
  for(let a=0;a<3;a++){put(M,v(s,a),v(t,a));put(M,v(s,a),v(t,a+1));put(M,v(t,a),v(s,a+1));}
  for(let a=0;a<3;a++){put(M,v(i+1,a),v(h,a));put(M,v(h,a),v(i+1,a+1));}
 }
 return M;
}
function check(r,M){
 let N=3*(r+1), clockwise=i=>1+i%r, rot=(a,b,d)=>{
  let z=[];for(let x=a;x!==b;x=clockwise(x-1+d+r))z.push(x);
  return z;
 };
 let ph=(a,b)=>{let p=a/3|0,q=b/3|0;
  if(p===q)throw Error('no witness needed in a fixed triangle');
  if(!p)return [0,...R(r).map(i=>clockwise(q+i))];
  if(!q)return [...R(r).map(i=>clockwise(p-1+i)),0];
  return [...rot(p,q,1),0,...rot(clockwise(p-2+r),q,-1),q];
 };
 function solve(blocks,s,t){let M0=new Map([[s,[]]]);
  for(let j=1;j<blocks.length;j++){
   let a=blocks[j-1],b=blocks[j],D=new Map();
   for(let p of M0.keys())for(let q=0;q<3;q++){let x=3*a+(p+2)%3,y=3*b+q;
    if(M.get(key(x,y))===x)D.set(q,[...M0.get(p),p]);}
   M0=D;
  }
  A(M0.has(t));let phases=[...M0.get(t),t];
  return blocks.flatMap((i,j)=>R(3).map(k=>3*i+(phases[j]+k)%3));
 }
 let hits=0;
 for(let a=0;a<N;a++)for(let b=0;b<N;b++)if(a!==b&&!M.has(key(a,b))){
  let p=solve(ph(a,b),a%3,(b+1)%3);
  A.equal(p.length,N);A.equal(new Set(p).size,N);A.equal(p[0],a);A.equal(p.at(-1),b);
  A(p.slice(1).every((v,j)=>M.get(key(p[j],v))===p[j]));hits++;
 }
 let w=solve(R(r+1),0,0);
 if(M.get(key(w.at(-1),0))!==w.at(-1)){
 // Find a final rim phase whose exit closes at hub phase zero.
  w=solve(R(r+1),0,1);
  if(M.get(key(w.at(-1),0))!==w.at(-1))w=solve(R(r+1),0,2);
 }
 A.equal(M.get(key(w.at(-1),0)),w.at(-1));
 return hits;
}
let standalone=0,nested=0,P=new Map();
for(let r=8;r<=24;r+=2){
 let M=wheel(r),N=3*(r+1);A.equal(M.size,6*N-15);standalone+=check(r,M);
 let sz=P.size,oldN=N-6;for(let [k,v] of M){
  let [a,b]=k.split(',').map(Number);if(P.has(k))A.equal(P.get(k),v);
  else if(r>8)A(a>=oldN||b>=oldN);P.set(k,v);
 }
 if(r>8)A.equal(P.size-sz,45);nested+=check(r,P);
}
console.log(standalone+' standalone and '+nested+' persistent ordered wheel witnesses with fixed Hamilton circuits.');
let S=[0,1,2],M=new Map(),x=3,y=4;
put(M,0,1);put(M,1,2);put(M,2,x);put(M,x,0);put(M,x,1);
put(M,y,0);put(M,1,y);put(M,2,y);put(M,x,y);
let z=0;
for(let N=5;N<=45;N++){
 A.equal(N*(N-1)/2-M.size,1+(N-5)*(N-4)/2);
 for(let i=0;i<S.length;i++)for(let j=i+2;j<S.length;j++)if(!M.has(key(S[i],S[j]))){
  let p=[...S.slice(j),x,...S.slice(i+1,j),y,...S.slice(0,i+1)];
  A.equal(new Set(p).size,N);A(p.slice(1).every((v,k)=>M.get(key(p[k],v))===p[k]));z++;
 }
 let a=S.at(-2),b=S.at(-1);
 put(M,a,N);put(M,N,b);put(M,x,N);put(M,N,y);S.splice(-1,0,N);
}
console.log(z+' one-vertex nested tape witnesses.');
