"use strict";
const assert=require("node:assert/strict");
function scan(k,E,a,b,extraJ=0,pen=true,ltop=Infinity){
 const K=k+1,r=k+E;
 let H=3;while(2**(H-1)<=2*H+3*E)H++;
 const J=H-1+extraJ,L=[[0,0,0]];
 if(b===0)for(let j=2;j<=Math.min(J,ltop);j++){
  const D=2**(j-1);if(D*(K-j)+a+1<=r)L.push([j,D,D*(K-j)]);
 }
 let D=new Map([["1,"+b,{v:1,w:b,mp:0,mr:0}]]);
 for(let j=2;j<=J;j++){
  const U=2**(j-1),N=new Map();
  for(const x of D.values())for(const mp of pen?[0,1]:[0])
    for(const mr of x.v<=x.w?[0,1]:[0]){
      const v=mp?U-x.v:x.v,w=mr?U+x.v-x.w:x.v+x.w;
      if(b+w+(K-j)*v>r||a+k*b+v>r)continue;
      N.set(v+","+w,{v,w,mp:x.mp+(mp?2**j:0),mr:x.mr+(mr?2**j:0)});
    }
  D=N;
 }
 for(const x of D.values())for(const [l,lB,lA] of L){
  const A=a+k*b+x.v+lA,B=b+x.w+(K-J)*x.v+lB;
  if(A<=r&&B===r)return {...x,l,A,B,J};
 }
 return null;
}
function verify(k,E,a,b,h){
 const K=k+1,L=Array(K+1).fill(2n),r=k+E;
 L[0]-=2n*BigInt(a);L[1]-=2n*BigInt(b);L[k]-=2n;L[k+1]-=2n*BigInt(b);
 let row=L;
 for(let j=2;j<=K;j++)row=row.slice(1).map((y,i)=>{
  const minus=(i===1&&j===h.l)||(i===row.length-3&&Math.floor(h.mp/2**j)%2)||(i===row.length-2&&Math.floor(h.mr/2**j)%2);
  if(minus)assert(row[i]>=y);
  return minus?row[i]-y:row[i]+y;
 });
 const top=1n<<BigInt(K);
 assert.equal(row[0],top-2n*BigInt(h.A));assert.equal(row[1],top-2n*BigInt(r));assert(row[0]>=row[1]);
 return row.map(String);
}
let checked=0,admitted=0,extra=0,firstPen,firstL3;
for(let k=11;k<=47;k+=2)for(let E=2;E+k<k*(k-1)/2;E+=2){
 if(k>27&&E%18)continue;
 for(let a=0;a<2;a++)for(let b=0;b<2;b++){
 const w=scan(k,E,a,b);
 assert.equal(Boolean(w),Boolean(scan(k,E,a,b,1)));checked++;
 if(!w)continue;
 const row=verify(k,E,a,b,w);admitted++;
 if(w.mp&&!scan(k,E,a,b,0,false)){if(!firstPen)firstPen={k,E,a,b,w,row};extra++;}
 if(w.l>2&&!scan(k,E,a,b,0,true,2)&&!firstL3)firstL3={k,E,a,b,w,row};
 }
}
console.log({checked,admitted,extra,firstPen,firstL3});
