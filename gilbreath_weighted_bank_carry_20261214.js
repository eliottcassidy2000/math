"use strict";
const A=[0,2,3,4,5,7],B=[0,2,5,7],C=[0,7],bank=[A,B,C];
function d(S){const out=new Map();for(const a of S)for(const b of S)out.set(a-b,(out.get(a-b)||0)+1);return out;}
function M(S,T){const U=d(S),V=d(T),W=new Map();for(const [i,u] of U)for(const [j,v] of V)W.set(i-j,(W.get(i-j)||0)+u*v);const w=i=>W.get(i)||0;return [[w(0),2*w(8)],[w(1),w(7)+w(9)]];}
function stats(S,T){const [[a,b],[c,d]]=M(S,T),m=(S.length*T.length)**2,root=(a+d+Math.sqrt((a-d)**2+4*b*c))/(2*m);return {M:[[a,b],[c,d]],m,root,D2:-Math.log(root)/Math.log(8),trace:a+d,det:a*d-b*c};}
function law(word){
 const P=8**word.length;let out=Array(P).fill(0n);out[0]=1n;
 for(const v of word){const next=Array(P).fill(0n);for(let i=0;i<P;i++)if(out[i])for(const [x,m] of d(v)){
  next[(8*i+x+P)%P]+=out[i]*BigInt(m);
 }out=next;}
 return out;
}
function verify(S,T){
 const u=law(S),v=law(T),P=u.length;
 let direct=0n;
 for(let i=0;i<P;i++)direct+=(u[i]+u[(i+1)%P])*(v[i]+v[(i+1)%P]);
 let a=1n,b=1n;
 for(let i=S.length-1;i>=0;i--){
  const [[p,q],[r,s]]=M(S[i],T[i]);[a,b]=[a*BigInt(p)+b*BigInt(r),a*BigInt(q)+b*BigInt(s)];
 }
 if(direct!==2n*(a+b))throw Error('joint collision');
}
let state=0xf2026,checks=0;
const draw=()=>((state=(Math.imul(state,1664525)+1013904223)>>>0)%3);
for(let n=1;n<=4;n++)for(let j=0;j<120;j++){
 const S=Array.from({length:n},()=>bank[draw()]);
 const T=Array.from({length:n},()=>bank[draw()]);
 verify(S,T);checks++;
}
const t=[stats(A,A),stats(B,B),stats(A,B),stats(C,C)];
console.log(JSON.stringify({checks,t,normalizedRate:t[2].root/Math.sqrt(t[0].root*t[1].root)}));

// Entropy profile. All finite counts here are exact binary64 integers:
// for seven digits 2*36^7 is below 2^53. Only the logs/divisions are approximate.
function unitLog(t){
 const z=(t-1)/(t+1),z2=z*z;let u=z,total=0;
 for(let j=0;j<18;j++){total+=u/(2*j+1);u*=z2;}
 return 2*total;
}
const LN2=unitLog(2);
function posLog(x){let k=0;while(x<1){x*=2;k--;}while(x>=2){x*=0.5;k++;}
 return unitLog(x)+k*LN2;
}
function H(S,n){
 const P=8**n;let v=new Float64Array(P);v[0]=1;let mass=1;
 const ds=[...d(S)];
 for(let i=0;i<n;i++){
  const next=new Float64Array(P);for(let j=0;j<P;j++)if(v[j])for(const [x,m] of ds)next[(8*j+x+P)%P]+=v[j]*m;
  v=next;mass*=S.length**2;
 }
 let lo=0,hi=0;for(let j=0;j<P;j++){
  const x=v[j]/mass,y=(v[j]+v[(j+1)%P])/(2*mass);
  if(x)lo-=x*posLog(x);if(y)hi-=y*posLog(y);
 }
 return [lo,hi];
}
const entropy=[A,B].map(S=>{const x=H(S,6),y=H(S,7);return y.map((v,i)=>(v-x[i])/(3*LN2));});
console.log(JSON.stringify({entropy}));
