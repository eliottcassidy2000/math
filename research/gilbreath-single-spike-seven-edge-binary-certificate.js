'use strict';

const S=[];for(let f=0;f<2;f++)for(let g=0;g<3;g++)for(let w=0;w<2;w++)S.push([f,g,w]);
const id=(a,b,c)=>{if(a<0||a>1||b<0||b>2||c<0||c>1)throw Error("box "+[a,b,c]);return a*6+b*2+c};
const T=16,LN=144,MB=256,mul=T+1;
const nstate=new Int16Array(LN*MB*mul),xx=new Int16Array(nstate.length),vv=new Int16Array(nstate.length),hh=new Int8Array(MB),vv0=new Int16Array(LN*MB);vv0.fill(-1000);
const slopes=Array.from({length:8},(_,t)=>Array.from({length:8},(_,r)=>+((r&t)===r)));
function one(k,mask,x,hi){
 let a=new Int32Array(8),v=Int32Array.from([0,...S[Math.floor(k/12)],x,...S[k%12]]);
 if(hi)a[4]=1;let H=0,z=-1000,z0=0;
 for(let t=0;t<8;t++){
  const sl=slopes[t],h=mask>>t&1;H+=h;
  for(let r=7;r>=1;r--){
   const A=a[r]-a[r-1],C=v[r]-v[r-1];
   if(sl[r]===sl[r-1]){
    if(hi && A && A*(C+A*T)<0)throw Error("high crossing "+[k,mask,t,r,A,C]);
    const sg=(hi && A)?Math.sign(A):(C<0?-1:1);
    a[r]=sg*A;v[r]=sg*C;
   }else{
    const sg=sl[r]?1:-1;a[r]=sg*A;v[r]=sg*C+h;
   }
  }
  for(let r=4;r<=7;r++)if((r&(t+1))===r){
   const c=H-v[r]-t-1;
   if(a[r]===-1)z=Math.max(z,c);else if(a[r]===0)z0=Math.max(z0,c);else throw Error("live slope "+a[r]);
  }
 }
 const j=12*id(v[1],v[2],v[3])+id(v[5],v[6],v[7]);
 if(a.some((y,r)=>y!==(hi&&r===4?1:0)))throw Error("return slopes");
 return [j,v[4],hi?z:z0,z0,H]
}
for(let k=0;k<LN;k++)for(let m=0;m<MB;m++)for(let x=0;x<=T;x++){
 const h=x===T,[j,y,z,z0,H]=one(k,m,h?0:x,h),ix=(k*MB+m)*mul+x;
 nstate[ix]=j;xx[ix]=y;vv[ix]=z;hh[m]=H;if(h)vv0[k*MB+m]=z0;
}
let L=Array.from({length:LN},()=>Array(T).fill(Infinity)),U=Array(LN).fill(-Infinity);
for(let k=0;k<LN;k++)if(S[Math.floor(k/12)][1]<=1&&S[k%12][1]<=1)L[k][0]=L[k][1]=0;
let passes=0,M=0,w;
for(;;){let changed=false;
 const admit=(j,x,d)=>{if(x<T){if(d<L[j][x]){L[j][x]=d;changed=true}}else if(x-d>U[j]){U[j]=x-d;changed=true}};
 for(let k=0;k<LN;k++)for(let m=0;m<MB;m++){
  const b=(k*MB+m)*mul,H=hh[m];
  for(let x=0;x<T;x++)if(isFinite(L[k][x])){let p=b+x,d=L[k][x],z=vv[p]-d;if(z>M){M=z;w=["low",k,m,x,d]};admit(nstate[p],xx[p],d+8-H)}
  if(isFinite(U[k])){
   const p=b+T,j=nstate[p],dx=xx[p],z=Math.max(vv[p]+U[k],vv0[k*MB+m]-Math.max(0,T-U[k]));
   if(z>M){M=z;w=["high",k,m,U[k]]}
   const y=U[k]+dx+H-8;if(y>U[j]){U[j]=y;changed=true}
   for(let x=T;x+dx<T;x++)admit(j,x+dx,Math.max(0,x-U[k])+8-H)
  }
 }
 if(++passes>40)throw Error("did not close");
 if(!changed)break;
}
if(passes!==8||M!==1)throw Error('certificate mismatch');console.log({passes,M,w,states:LN,threshold:T});
