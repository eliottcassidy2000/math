
"use strict";
const S=[];for(let f=0;f<=1;f++)for(let g=0;g<=2;g++)for(let w=0;w<=1;w++)S.push([f,g,w]);
function block(init,mask,x){
 let e=[0,...init,x],H=0,best=0;
 for(let t=0;t<8;t++){
  let h=(mask>>t)&1,sl=Array.from({length:5},(_,r)=>+((r&t)===r)),v=[0];
  for(let r=1;r<=4;r++)v[r]=sl[r]===sl[r-1]?Math.abs(e[r]-e[r-1]):(sl[r]?e[r]-e[r-1]:e[r-1]-e[r])+h;
  e=v;H+=h;
  if((4&(t+1))===4)best=Math.max(best,H-e[4]-(t+1));
 }
 const j=S.findIndex(w=>w.join()===e.slice(1,4).join());
 if(j<0)throw Error("lower box");
 return [j,e[4],H,best];
}
const L=S.map(()=>Array(8).fill(Infinity)),U=S.map(()=>-Infinity);
for(let i=0;i<12;i++)if(S[i][1]<=1)L[i][0]=L[i][1]=0;
let passes=0,max=0;
for(;;){
 let changed=false;
 function admit(j,x,D){
  if(x<8){if(D<L[j][x]){L[j][x]=D;changed=true}}
  else if(x-D>U[j]){U[j]=x-D;changed=true}
 }
 for(let i=0;i<12;i++)for(let mask=0;mask<256;mask++){
  for(let x=0;x<8;x++)if(isFinite(L[i][x])){
   const [j,y,H,z]=block(S[i],mask,x);
   max=Math.max(max,z-L[i][x]);admit(j,y,L[i][x]+8-H);
  }
  if(isFinite(U[i])){
   const [j,y,H,z]=block(S[i],mask,100),dx=y-100,C=z-100;
   max=Math.max(max,C+U[i]);
   const next=U[i]+dx+H-8;
   if(next>U[j]){U[j]=next;changed=true}
   for(let x=8;x+dx<8;x++)admit(j,x+dx,Math.max(0,x-U[i])+8-H);
  }
 }
 if(++passes>50)throw Error("did not close");
 if(!changed)break;
}
if(max!==1||passes!==4)throw Error("certificate mismatch");
const b=[..."0000010000011"].map(Number);let s=1<<4;
for(let t=0;t<12;t++){for(let j=0;j<12-t;j++){
 const x=b[j],y=b[j+1],l=s>>j&1,r=s>>(j+1)&1;
 b[j]=l===r?Math.abs(x-y):l?x-y:y-x;
}s^=s>>1;}
if((s&1)!==1||b[0]!==-13)throw Error("missing sharp witness");
console.log({passes,max,L,U});
