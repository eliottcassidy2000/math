"use strict";
const assert=(ok,msg)=>{if(!ok)throw Error(msg);};
const q=2n,Q=128n, n=7;
const d=Number(Q), pow=(a,b)=>a**BigInt(b);
function mul(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&d)a^=d|3;}return c;}
function frob(a,k){for(let i=0;i<k;i++)a=mul(a,a);return a;}
const e=Array.from({length:d},(_,i)=>i);
for(const x of e)assert(frob(x,7)===x,"field modulus");
for(const x of e.slice(1))assert(e.some(y=>mul(x,y)===1),"field inverse");
const table=e.map(a=>e.map(x=>mul(a,x)));
const H=(Q-1n)**2n, B=q*q+q+1n;
function read(exp){
 const px=e.map(x=>frob(x,exp)), xx=e.map(x=>frob(x,1));
 const z=Array(8).fill(0n);
 for(let lead=0;lead<=1;lead++)for(const a of e)for(const b of e){
  let hit=1;for(let x=1;x<d;x++)if((table[a][xx[x]]^table[b][x]^(lead?px[x]:0))===0)hit++;
  const k=Math.log2(hit);assert(Number.isInteger(k),"kernel size");
  z[k]+=lead?Q-1n:1n;
 }
 return z;
}
function gc(t,j){if(j<0||j>t)return 0n;let a=1n,b=1n;for(let k=0;k<j;k++){a*=pow(q,t-k)-1n;b*=pow(q,j-k)-1n;}assert(a%b===0n,"Gaussian integer");return a/b;}
function ap(k){
 let z=0n;for(let j=0;j<=n;j++)z+=gc(n,j)*(j%2?-1n:1n)*pow(q,j*(j-1)/2)*pow(Q,Math.max(k-j,0));
 return z;
}
function four(h){
 let sum=0n;
 for(let j=0;j<=n;j++){
  const r=n-j;let f=(r%2?-1n:1n)*pow(q,n*(n-1)/2);
  for(let k=1;k<=n-r;k++)f*=pow(q,k)-1n;
  sum+=f*h[j];
 }
 assert(sum%Q**3n===0n,"dual divisibility");
 return sum/Q**3n;
}
const a=read(2), b=read(3), diff=[-(q**3n)*H,q*B*H,-B*H,H,0n,0n,0n,0n];
assert(a[0]===ap(3)&&b[0]===ap(3)-q**3n*H,"triple inversion count");
assert(diff.every((v,i)=>b[i]-a[i]===v),"rank-distribution correction");
assert(four(a)===ap(4)&&four(b)===ap(4)+q**6n*H,"dual inversion count");
console.log(JSON.stringify({ap3:String(a[0]),gapped3:String(b[0]),ap4:String(four(a)),gapped4:String(four(b)),rankA:a.map(String),rankB:b.map(String)}));
