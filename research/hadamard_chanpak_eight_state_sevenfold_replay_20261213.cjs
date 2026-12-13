"use strict";
function H(out,starts){
const n=out.length,q=1<<n, dp=new Float64Array(n*q);
for(const x of starts)dp[n*(1<<x)+x]=1;
for(let M=1;M<q;M++){
let cur=M;
while(cur){let b=cur&-cur,x=31-Math.clz32(b),v=dp[n*M+x];cur^=b;if(!v)continue;
let R=out[x]&~M;
while(R){let d=R&-R;R^=d;dp[n*(M|d)+31-Math.clz32(d)]+=v;}
}}
let h=0;for(let i=0;i<n;i++)h+=dp[n*(q-1)+i];return h;
}

const isPrime=n=>{if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;};
const out=[];
for(let r=0;r<=4;r++){
  const n=7+r,L=r*(r+1)/2,hist={}, primePairs=[];
  for(let m=0;m<(1<<L);m++){
    let a=Array(n).fill(0);
    function add(i,j,on){if(on)a[i]|=1<<j;else a[j]|=1<<i;}
    for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)add(i,j,j-i<=3);
    let k=0;
    for(let j=0;j<r;j++){let eq=m>>k++&1;for(let i=0;i<7;i++)add(i,7+j,eq);}
    for(let i=0;i<r;i++)for(let j=i+1;j<r;j++)add(7+i,7+j,m>>k++&1);
    let h=H(a,Array.from({length:n},(_,i)=>i))/7;
    if(!Number.isInteger(h))throw [r,m,h];
    if(isPrime(h))primePairs.push([h,m]);
    hist[h]=(hist[h]??0)+1;
  }
out.push([r,Object.keys(hist).map(Number).sort((a,b)=>a-b),[...new Set(primePairs.map(x=>x[0]))].sort((a,b)=>a-b)]);
}
console.log(out);
const witnesses={"593":{"n":9,"A":[478,348,376,480,136,339,400,294,16],"k":413},"827":{"n":9,"A":[362,476,113,500,481,450,128,261,68],"k":317},"8069":{"n":10,"A":[702,312,922,816,224,68,15,874,625,114],"k":5836}};
for(const [p,{n,A}] of Object.entries(witnesses)) {
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if((A[i]>>j&1)+(A[j]>>i&1)!==1)throw "not a tournament";
  if(H(A,Array.from({length:n},(_,i)=>i))!==Number(p)||!isPrime(Number(p)))throw "not a prime witness";
}
function sections(){
function perms(n){const out=[];function go(p){if(p.length===n){out.push(p);return;}for(let i=0;i<n;i++)if(!p.includes(i))go(p.concat(i));}go([]);return out;}
const pc=n=>{let a=0;while(n){a+=n&1;n>>=1;}return a;};
let C=Array(8).fill(0);
for(const p of perms(7)){
 let B=0;for(let i=0;i<6;i++)if((p[i+1]-p[i]+7)%7>3)B|=1<<i;
 for(let cut=0;cut<64;cut++)if((cut&B)===B)C[pc(cut)+1]++;
}
function coeff(n,mask){
 const S=Array(n+2).fill(0),M=Array.from({length:n},()=>Array(n).fill(0));
 let k=n;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){M[i][j]=mask>>k++&1;M[j][i]=1-M[i][j];}
 const B=i=>mask>>i&1;
 for(const p of perms(n))for(let g=1;g<(1<<(n+1));g++){
 let ok=true;for(let i=0;i<=n;i++){
 const has=(g>>i&1)!==0;
 if(has){if(i>0&&B(p[i-1]))ok=false;if(i<n&&!B(p[i]))ok=false;}
 else if(i>0&&i<n&&!M[p[i-1]][p[i]])ok=false;
 }
 if(ok)S[pc(g)]++;
 }
 return S;
}
return {C,read:[[2,2],[3,4],[3,17],[4,12]].map(([n,m])=>{
 const S=coeff(n,m);return [n,m,S,S.reduce((v,c,i)=>v+c*C[i],0)/7];
})};
}
console.log(sections());
function f(){
let hist={},hits=[],tested=0;
function pathStats(n,z){
 const out=Array(n).fill(0);let bit=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(z>>bit++&1)out[i]|=1<<j;else out[j]|=1<<i;
 const q=1<<n, D=new Int32Array(n*q),H=new Int32Array(q);H[0]=1;
 for(let i=0;i<n;i++)D[n*(1<<i)+i]=1;
 for(let M=1;M<q;M++)for(let i=0;i<n;i++)if(M>>i&1){const a=D[M*n+i];if(a===0)continue;H[M]+=a;
 for(let j=0;j<n;j++)if(!(M>>j&1)&&(out[i]>>j&1))D[(M|1<<j)*n+j]+=a;}
 return H;
}
for(let n=1;n<=6;n++)for(let m=0;m<(1<<(n*(n-1)/2));m++){
 const H=pathStats(n,m),F=H.length-1;if(H[F]!==25)continue; tested++;
 let p2=0;for(let j=0;j<=F;j++)p2+=H[j]*H[F^j];
 let p3=0;for(let j=0;j<=F;j++){const b=F^j;for(let k=b;;k=(k-1)&b){p3+=H[j]*H[k]*H[b^k];if(!k)break;}}
 const tag=[n,p2,p3].join(",");hist[tag]=(hist[tag]??0)+1;if(p2===284&&p3===1731)hits.push([n,m]);
}
return {hist,hits,tested};
}
console.log(f());
const fs=require("node:fs");
const list=fs.readFileSync("05-knowledge/results/n7_class_reps_boxeph_S152.txt","utf8").trim().split(/\s+/).map(Number);
if(list.length!==456)throw "need frozen order-7 representatives";
const audit=eval(f.toString().replace("for(let n=1;n<=6;n++)for(let m=0;m<(1<<(n*(n-1)/2));m++){","for(let n=7;n<=7;n++)for(const m of list){")+";f()");
console.log(audit);

{
function H(out,starts){
const n=out.length,q=1<<n, dp=new Float64Array(n*q);
for(const x of starts)dp[n*(1<<x)+x]=1;
for(let M=1;M<q;M++){
let cur=M;
while(cur){let b=cur&-cur,x=31-Math.clz32(b),v=dp[n*M+x];cur^=b;if(!v)continue;
let R=out[x]&~M;
while(R){let d=R&-R;R^=d;dp[n*(M|d)+31-Math.clz32(d)]+=v;}
}}
let h=0;for(let i=0;i<n;i++)h+=dp[n*(q-1)+i];return h;
}

function board(A,B) {
  const sizes=[A<0?1:7,B<0?1:7,1], types=[A,B,-1], n=sizes.reduce((x,y)=>x+y,0), lab=[];
  for(let i=0;i<3;i++)for(let j=0;j<sizes[i];j++)lab.push([i,j]);
  const out=lab.map(([i,x])=>lab.reduce((mask,[j,y],k)=>{
    if(i!==j)return (j-i+3)%3===1?mask|1<<k:mask;
    if(x===y)return mask;
    return (types[i]===0?[1,2,3]:[1,2,4]).includes((y-x+7)%7)?mask|1<<k:mask;
  },0));
  return H(out,Array.from({length:n},(_,i)=>i));
}
const a=[board(0,0),board(0,1),board(1,0),board(1,1)], q=board(-1,-1), one=[board(-1,0),board(0,-1)];
if(a[3]-a[2]-a[1]+a[0]!==196*q)throw "mixed";
if(a[2]-a[0]!==14*one[0]||a[1]-a[0]!==14*one[1])throw "single";
console.log({a,q,one});
}
function packing(S){
 const a=(i,j)=>S.includes((j-i+7)%7), tri=[],c={3:0,5:0,7:0,d:0};
 for(let i=0;i<7;i++)(function f(p,m){const k=p.length;if(k>=3&&k%2&&a(p.at(-1),i)){c[k]++;if(k===3)tri.push(m);}if(k===7)return;for(let j=i+1;j<7;j++)if(!(m>>j&1)&&a(p.at(-1),j))f(p.concat(j),m|1<<j);})([i],1<<i);
 for(let i=0;i<tri.length;i++)for(let j=0;j<i;j++)if(!(tri[i]&tri[j]))c.d++;
 return c;
}
const pack=[packing([1,2,3]),packing([1,2,4])]; console.log(pack);
if(JSON.stringify(pack)!=='[{"3":14,"5":28,"7":17,"d":14},{"3":14,"5":42,"7":24,"d":7}]')throw "packing inventory";
