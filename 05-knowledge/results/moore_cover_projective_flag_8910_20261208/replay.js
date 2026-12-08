"use strict";
const R=n=>Array.from({length:n},(_,i)=>i),ck=(b,m)=>{if(!b)throw Error(m)},Q=[0,2,3];
function A(x){const a=x>>1,b=x&1;return (b<<1)|(a^b);}
const F=x=>A(x^1)^1;
ck(Q.map(F).join()==="2,3,0"&&F(1)===1,"3+1 affine orbit");
const mod=(x,n)=>(x%n+n)%n;
function components(n,next){
 let seen=new Set(),out=[];
 for(let x=0;x<n;x++)if(!seen.has(x)){let v=x,len=0;while(!seen.has(v)){seen.add(v);v=next(v);len++;}out.push(len);}
 return out.sort((x,y)=>x-y);
}
for(let m=3;m<=13;m+=2){
 for(const t of [0,1])ck(components(2*m,x=>x%m===m-1?mod(x+t*m+1-m,2*m):x+1).join()===(t?String(2*m):[m,m].join()),"two-sheet cover");
 const S=x=>x%m===m-1?Q.indexOf(F(Q[Math.floor(x/m)]))*m:x+1;
 ck(components(3*m,S).join()===String(3*m)&&R(3*m).every(x=>S(x)%m===(x+1)%m),"three-sheet cover");
}
const C=x=>x%2?3*x+1:x/2,v2=x=>{let n=0;while(x%2===0){x/=2;n++;}return n};
const flag=x=>v2(x)===1?0:v2(x)===2?2:3;
const minus=[1,3,5,7].map(x=>flag(3*x-1)),plus=[1,3,5,7].map(x=>flag(3*x+1));
ck(minus.join()==="0,3,0,2"&&plus.join()==="2,0,3,0","Collatz flags");
let x=9,steps=0;while(x!==8){x=C(x);steps++;if(x===10)ck(steps===13,"crosses 10");}ck(steps===16,"crosses 8");
const path=[8,1,15,10,6,3,13,12,4,5,11,14,2,7,9],sums=new Set(path.slice(1).map((x,i)=>x+path[i]));
ck(new Set(path).size===15&&[...sums].sort((a,b)=>a-b).join()==="9,16,25","square-sum path");
for(let k=1;k<=6;k++){
 const m=3**k,M=3*m,h=(M+1)/2;
 for(let v=0;v<m;v++){
  ck(new Set(R(3).map(i=>mod(h*(v+i*m),M))).size===3,"divide two permutes fibre");
  ck(new Set(R(3).map(i=>mod(h*(3*(v+i*m)+1),M))).size===1,"odd branch collapses fibre");
 }
}
console.log({flagCycle:Q.map(x=>[x,F(x)]),minus,plus,steps9to8:steps,squareSums:[...sums]});
