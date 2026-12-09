"use strict";
const assert=require("node:assert/strict");
function spectrum(n) {
 const id=Array.from({length:n},()=>Array(n).fill(-1));let d=0;
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)
  if(v!==u+1 && !(u===0&&v===n-1))id[u][v]=id[v][u]=d++;
 const f=new Int32Array(1<<d),m=1<<(n-1),p=Array(n),base=1<<(n-1);
 const even=[];
 for(let s=0;s<m;s++){let r=0,ok=true;for(let i=0;i<=n-1;i++)if((s>>i)&1)r^=1;else if(r){ok=false;break;} if(ok)even.push(s);}
 function visit(i,used) {
  if(i<n){for(let u=0;u<n;u++)if(!(used&(1<<u))){p[i]=u;visit(i+1,used|(1<<u));}return;}
  const ids=[],sg=[];
  for(let j=0;j<n-1;j++){
   const u=p[j],v=p[j+1],k=id[u][v];ids.push(k<0?0:1<<k);
   sg.push(k>=0?(u<v?1:-1):((u+1)%n===v?1:-1));
  }
  for(const s of even){let k=0,a=1;for(let j=0;j<n-1;j++)if((s>>j)&1){k|=ids[j];a*=sg[j];} f[k]+=a;}
 }
 visit(0,0);
 const numerMean=f[0], numerVar=Array.from(f.slice(1)).reduce((a,x)=>a+BigInt(x)*BigInt(x),0n);
 for(let b=1;b<f.length;b*=2)for(let k=0;k<f.length;k+=b*2)for(let j=k;j<k+b;j++){
  const u=f[j],v=f[j+b];f[j]=u+v;f[j+b]=u-v;
 }
 const hist=new Map;
 for(let v of f){if(v%base!==0||v<=0||!(v/base%2))throw Error("bad H");const h=v/base;hist.set(h,(hist.get(h)??0)+1);}
 return {n,d,numerMean,numerVar:String(numerVar),hist:[...hist].sort((a,b)=>a[0]-b[0])};
}
const data=[3,4,5,6,7,8].map(spectrum);
function fact(n){let y=1n; for(let k=2n;k<=n;k++)y*=k;return y;}
function binom(n,k){if(k<0||n<k)return 0n;return fact(BigInt(n))/fact(BigInt(k))/fact(BigInt(n-k));}
function meanNumer(n){
 let numer=fact(BigInt(n));
 for(let j=1;2*j<n;j++)for(let k=1;k<=j&&k<=n-2*j;k++){
  const subsets=BigInt(n)*binom(j-1,k-1)*binom(n-2*j-1,k-1)/BigInt(k);
  numer+=subsets*(1n<<BigInt(k))*fact(BigInt(n-2*j));
 }
 return numer;
}
for(const {n,d,hist,numerMean,numerVar} of data){
 assert.equal(BigInt(numerMean),meanNumer(n));
 assert.equal(hist.reduce((s,[,w])=>s+w,0),2**d);
 let second=0n;const p=1n<<BigInt(n-1);
 for(const [h,count] of hist){
  const gcd=(a,b)=>b?gcd(b,a%b):a;
  assert.equal(count%(n/gcd(n,h)),0);
  second+=BigInt(count)*(BigInt(h)*p-BigInt(numerMean))**2n;
 }
 assert.equal(second/BigInt(2**d),BigInt(numerVar));
 console.log(n,d,hist.length,hist.at(0)[0],hist.at(-1)[0],numerMean,numerVar);
 if(process.argv.includes("--all")) console.log(hist.map(x=>x.join(":")).join(" "));
}
// Busch's f(9)=75 excludes all larger strong orders below 75.
const groups={};
for(let h=23;h<75;h+=2){
 let k=data.filter(x=>x.hist.some(y=>y[0]===h)).map(x=>x.n).join(",");
 assert(k);
 (groups[k]??=[]).push(h);
}
assert.deepEqual(groups,{"6":[23],"7":[35,39,47,55,67],"8":[63],"6,7":[25,27,29,31,33,37,41,43],"6,7,8":[45],"7,8":[49,51,53,57,59,61,65,69,71,73]});
console.log(JSON.stringify(groups));
