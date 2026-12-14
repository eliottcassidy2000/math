"use strict";

const H=[0,6,14,24,32,42,50,56,60,62,66,72,80,90,92,102,104,114,122,132,134,144,146,156,164,174,182,192,200,210,212,216];
const Z=[-34,-28,-24,-18,-10,-6,224,234,240,242,246,252,254,260,266,270,276,284];
const mod=(x,p)=>(x%p+p)%p;
function primeRows(Y) {
 const composite=new Uint8Array(Y+1),out=[];
 for(let p=2;p<=Y;p++)if(!composite[p]){
  for(let q=p*p;q<=Y;q+=p)composite[q]=1;
  const used=new Set(H.map(x=>mod(x,p)));
  out.push([p-used.size,Z.map(x=>used.has(mod(x,p))?-1:mod(x,p))]);
 }
 return out;
}

const SCALE=10000000000000n, unit=Number(SCALE);
function atanhLogLower(a,b){
 // Returns lower approximation to log((b+a)/(b-a)), 0 <= a/b <= 1/3.
 let A=a,B=b,s=0n;
 for(let i=0;i<25;i++){
  s+=(2n*SCALE*A)/(BigInt(2*i+1)*B);
  A*=a*a; B*=b*b;
 }
 return s; // flooring and the omitted tail cost strictly less than 26 units
}
const L2=atanhLogLower(1n,3n);
function logLower(x){
 if(x<1||x>318)throw Error("log domain");
 let j=0,t=1;while(2*t<=x){t*=2;j++;}
 return Number(BigInt(j)*L2+atanhLogLower(BigInt(x-t),BigInt(x+t)));
}
// j <= 8, so each cached log is within 234 units of its exact value.
const logE=234;
const L=Array.from({length:319},(_,i)=>i===0?0:logLower(i));
function assertInteger(x){if(!Number.isSafeInteger(x))throw Error("unsafe integer");}
const N=1<<18, raw=new Float64Array(N), inter=new Float64Array(N), pairOnly=new Float64Array(N);
const pairB=Array.from({length:18},()=>Array(18).fill(0)), card=new Uint8Array(N);
let rawBudget=0, interBudget=0;
const P=primeRows(318);
for(const [m,M] of P){
 const classes=M.map(x=>x<0?0:M.reduce((v,y,i)=>v|(x===y?1<<i:0),0));
 const A=new Uint8Array(N),B=new Uint8Array(N);
 for(let i=0;i<18;i++)for(let j=0;j<i;j++){
  if(M[i]<0||M[j]<0)continue;
  pairB[i][j]+=M[i]===M[j]?L[m]-L[m-1]:L[m]+L[m-2]-2*L[m-1];
 }
 const diff=L[m-1]-L[m];
 let B0=0,B1=0;
 for(let s=1;s<N;s++){
  const t=s&(s-1),i=31-Math.clz32(s^t);
  A[s]=A[t]+Number(classes[i]!==0&&(classes[i]&t)===0);B[s]=B[t]+Number(classes[i]!==0);
  if(m<=A[s])throw Error("inadmissible collar");
  const z=L[m-A[s]]-L[m], w=z-B[s]*diff;
  raw[s]+=z;inter[s]+=w;B0=Math.max(B0,Math.abs(z));B1=Math.max(B1,Math.abs(w));
 }
 rawBudget+=B0;interBudget+=B1;
}
assertInteger(rawBudget);assertInteger(interBudget);
assertInteger(pairB.reduce((u,row)=>u+row.reduce((v,x)=>v+Math.abs(x),0),0));
const best=Array.from({length:3},()=>Array.from({length:19},()=>[-Infinity,-Infinity,-1]));
for(let s=0;s<N;s++){
 if(s){
  const t=s&(s-1),i=31-Math.clz32(s^t);card[s]=1+card[t];pairOnly[s]=pairOnly[t];
  // The low bit is i, so all other bits are j>i.
  for(let z=t;z;z&=z-1)pairOnly[s]+=pairB[31-Math.clz32(z&-z)][i];
 }
 const k=card[s], vals=[raw[s],inter[s],pairOnly[s]];
 for(let z=0;z<3;z++){
  const q=best[z][k],v=vals[z];
  if(v>q[0]){q[1]=q[0];q[0]=v;q[2]=s;}else if(v>q[1])q[1]=v;
 }
}
for(let k=1;k<=17;k++)for(let i=0;i<3;i++){
 if(k===1&&i>0)continue; // relative and pair-only criteria are identically one on singletons.
 const maxError=logE*P.length*[2,2+2*k,4*k*(k-1)/2][i];
 if(best[i][k][0]-best[i][k][1]<=2*maxError)throw Error("not unique");
}
const label=s=>Z.filter((_,i)=>(s>>i)&1);
const Nonnested=[];
const disagreement=[];
for(let k=1;k<18;k++){
 const x=best[0][k][2],y=best[0][k+1][2];
 if((x&y)!==x)Nonnested.push(k);
 if(k>1&&best[1][k][2]!==best[2][k][2])disagreement.push(k);
}
if(Nonnested.join()!=="11"||disagreement.join()!=="11,13,14,15")throw Error("conclusions");
const eleven=best[0][11][2],twelve=best[0][12][2];
let extend=-1, val=-Infinity;
for(let j=0;j<18;j++)if(((eleven>>j)&1)===0){
 const q=eleven|(1<<j);
 if(raw[q]>val){extend=q;val=raw[q]}
}
if(extend<0||!(best[0][12][0]-val>4*logE*P.length))throw Error("nested upper bound");
console.log({greedyTheorem:{removed:label(eleven&~twelve),added:label(twelve&~eleven),
 extension:label(extend&~eleven),approxAdvantage:Math.exp((best[0][12][0]-val)/unit)},disagreement});
for(let k=1;k<=18;k++)console.log(k,...best.map(z=>label(z[k][2])));
