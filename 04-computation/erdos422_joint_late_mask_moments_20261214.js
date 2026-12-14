"use strict";
const L=1<<20,U=L<<1,T=1<<22,N=1<<24,Q=new Int32Array(N+1);
const x=new Uint8Array(L),y=new Uint8Array(L);Q[1]=Q[2]=1;let minLate=Infinity,lastBand=0;
for(let n=3;n<=N;n++){
 const a=n-Q[n-1],b=n-Q[n-2];if(a<=0||b<=0||a>=n||b>=n)throw Error("illegal "+n);
 const v=Q[n]=Q[a]+Q[b];if(n>T)minLate=Math.min(minLate,v);
 if(v>=L&&v<U){lastBand=n;if(n<=T){if(x[v-L]===255)throw Error("counter");x[v-L]++;}else y[v-L]=1;}
}
const E=new Int32Array(13),H=new Int32Array(13);
for(let i=0;i<L;i++){if(x[i]>12)throw Error("cap");E[x[i]]++;if(y[i])H[x[i]]++;}
const C=E.map((x,j)=>x-H[j]);
if(E[0]!==148177||H[0]!==6351||C[0]!==141826||H.reduce((a,b)=>a+b,0)!==26247)throw Error("counts");
function lagrange(count,roots){
 const z=[0,...roots];
 return z.map(a=>{
  const rest=z.filter(b=>b!==a);
  let den=rest.reduce((m,b)=>m*BigInt(a-b),1n),num=0n;
  for(let j=0;j<count.length;j++)num+=BigInt(count[j])*rest.reduce((m,b)=>m*BigInt(j-b),1n);
  if(den<0n){den=-den;num=-num;}return [num,den];
 });
}
for(const roots of [[1,2,3,6,7],[1,2,3,4,5,7,8],[1,2,3,4,5,7,8,12],[1,2,3,4,5,6,7,9,10]]){
 const ws=lagrange(C,roots);
 if(ws.some(([n,d])=>n<0n||d<=0n))throw Error("negative matching weights");
 const den=roots.reduce((m,a)=>m*BigInt(a),1n);
 for(let j=1;j<=12;j++)if(roots.reduce((m,a)=>m*BigInt(a-j),1n)>0n)throw Error("polynomial positive");
 console.log({roots,lowerCount:Number(ws[0][0])/Number(ws[0][1]),percentage:100*Number(ws[0][0])/Number(ws[0][1])/L});
}
const U6=[1,2,3,4,6,7],w=lagrange(H,U6)[0];
if(w[0]*7n!==44719n*w[1])throw Error("late bound");
console.log({T,N,earlyHoles:E[0],lateRepairs:H[0],holesAtN:C[0],minLate,lastBand,lateUpper:Number(w[0])/Number(w[1])});
