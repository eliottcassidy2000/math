// Exact Dirichlet-beta slab PSD and log-window obstruction.
"use strict";
const Q=10n**30n;
const need=(v,m)=>{if(!v)throw Error(m);};
function floor(a,b){if(b<=0n)throw Error("denominator");return a>=0n?a/b:-((-a+b-1n)/b);}
const ceil=(a,b)=>-floor(-a,b);
function I(a,b=1){return [floor(BigInt(a)*Q,BigInt(b)),ceil(BigInt(a)*Q,BigInt(b))];}
const add=([a,b],[c,d])=>[a+c,b+d],neg=([a,b])=>[-b,-a],sub=(a,b)=>add(a,neg(b));
function mul([a,b],[c,d]){const z=[a*c,a*d,b*c,b*d].sort((x,y)=>x<y?-1:x>y?1:0);return [floor(z[0],Q),ceil(z[3],Q)];}
function div(x,[a,b]){return mul(x,[floor(Q*Q,b),ceil(Q*Q,a)]);}
const pow=(a,n)=>{let z=I(1);while(n--)z=mul(z,a);return z;};
function rt(n){if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y;}}
function sqrt([a,b]){const l=rt(a*Q),u=rt(b*Q);return [l,u*u===b*Q?u:u+1n];}
function logNear(x){
 const w=div(sub(x,I(1)),add(x,I(1))),w2=pow(w,2);need(w[0]>=0n&&w[1]<I(1,2)[0],"log domain");
 let t=w,z=I(0);
 for(let k=0;k<115;k++){z=add(z,div(t,I(2*k+1)));t=mul(t,w2);}
 z=mul(I(2),z);
 // With w<1/2 the omitted real tail is <2^-228 < 1/Q.
 return [z[0],z[1]+1n];
}
const log2=logNear(I(2));
function log(x){
 let k=0;
 while(x[0]>=2n*Q){x=div(x,I(2));k++;}
 need(x[0]>=Q&&x[1]<3n*Q,"log normalization");
 return add(logNear(x),mul(I(k),log2));
}
function atanInv(q){
 const x=I(1,q), xx=neg(pow(x,2));
 let t=x,z=I(0);
 for(let k=0;k<50;k++){z=add(z,div(t,I(2*k+1)));t=mul(t,xx);}
 return [z[0]-1n,z[1]+1n];
}
const abs=([a,b])=>a>=0n?[a,b]:b<=0n?[-b,-a]:[0n,(-a>b?-a:b)];
function cos(x){
 let d=0;
 while(abs(x)[1]>Q){x=div(x,I(2));d++;}
 const y=neg(pow(x,2));let q=I(1),t=I(1);
 for(let j=1;j<=24;j++){t=div(mul(t,y),I((2*j-1)*2*j));q=add(q,t);}
 q=[q[0]-1n,q[1]+1n];
 for(let j=0;j<d;j++)q=sub(mul(I(2),pow(q,2)),I(1));
 return q;
}

const ticks=100000000000;
const full=[602094890469,1024377030416,1298809801231,1634260710458,1829199319612,2145061134398,2327837652045,2572875642508,2835963434302,2965638401459,3259218652711,3419995750921,3614288045830,3851192314171,4032267406669,4180708462000,4461789105866,4559958439679,4774156228093,4972312932378,5168609345287,5276882076780,5526754358469,5693437405520,5811670711067];
// Each positive ordinate is in [full[i],full[i]+1]/ticks.
// Source: https://www.lmfdb.org/L/1/2e2/4.3/r1/0/0 and its Reliability page.
const IDs=[0,1,2,3,5,8,10,13], z=IDs.map(i=>full[i]), m=z.length,L=2;
const small=z.map(x=>Math.floor(x/100000)),H=29030000;
const maxSpan=5806100000000;
need(2*(H+L*m)*100000<maxSpan&&maxSpan<full.at(-1),"slab height below the final listed ordinate");
need((2*L+1)*z.reduce((a,b)=>a+b,0)<2**53&&H**2<2**53,"exact integer arithmetic in indexing");
let checked=0,minGap=Infinity;
function sep(i,s,rad,nz){
 if(i===m){
  if(!nz||(nz===1&&rad===1))return;
  const u=Math.abs(s);
  if(u>maxSpan+rad)return;
  checked++;
  need(u>rad,"coincident vertices");
  let a=0,b=full.length;
  while(a<b){const k=(a+b)>>1;if(full[k]<u)a=k+1;else b=k;}
  for(const k of [a-1,a])if(k>=0&&k<full.length){
   const v=Math.abs(full[k]-u)-rad-1;
   need(v>0,"an unintended zero difference was not excluded");
   minGap=Math.min(minGap,v);
  }
  return;
 }
 for(let t=-2*L;t<=2*L;t++)sep(i+1,s+t*z[i],rad+Math.abs(t),nz+Number(t!==0));
}
sep(0,0,0,0);
const vec=Array(m).fill(0), HH=BigInt(H)**2n;
let D=0n,nn=0;
const numer=Array(m).fill(0n);
function w(s,p){return (HH-BigInt(s)**2n)*p;}
function sum(i,s,p){
 if(i===m){
  if(Math.abs(s)>=H)return;
  nn++;const a=w(s,p);D+=a*a;
  for(let j=0;j<m;j++)if(vec[j]<L&&Math.abs(s+small[j])<H){
   const pp=p/BigInt(L+1-Math.abs(vec[j]))*BigInt(L+1-Math.abs(vec[j]+1));
   numer[j]+=a*w(s+small[j],pp);
  }
  return;
 }
 for(let t=-L;t<=L;t++){vec[i]=t;sum(i+1,s+t*small[i],p*BigInt(L+1-Math.abs(t)));}
}
sum(0,0,1n);
const coeff=[6983,-7370,528,5139,-4183,3098,-2173,681];
for(let j=0;j<m;j++)need(D*BigInt(Math.abs(coeff[j]))<10000n*numer[j],"Rayleigh coefficient "+j);
const g=z.map(v=>[I(v,ticks)[0],I(v+1,ticks)[1]]);
const c=coeff.map(v=>I(v,10000));
const T=div(log(I(51,20)),I(2)), N=2048;
need(T[1]<Q,"log half-width");
const curvature=g.reduce((v,x,i)=>add(v,mul(abs(c[i]),pow(x,2))),I(0));
need(curvature[1]<I(5000)[0],"curvature ceiling");
let point=Q;
for(let k=0;k<=N;k++){
 const t=mul(T,I(k,N)),v=g.reduce((v,x,i)=>add(v,mul(c[i],cos(mul(x,t)))),I(0));
 if(v[0]<point)point=v[0];
}
const err=I(5000,8*N*N), lb=point-err[1];
need(lb>I(252,1000)[1],"positive interval margin");
console.log({slabVertices:nn,auditedDifferenceVectors:checked,minimumNonAxisZeroGapTicks:minGap,
 rayleighWeights:numer.map(n=>Number(n)/Number(D)),dualLower:Number(lb)/Number(Q)});