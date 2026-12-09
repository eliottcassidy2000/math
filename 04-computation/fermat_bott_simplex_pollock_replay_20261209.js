"use strict";

const assert=(x)=>{if(!x)throw Error("certificate failed")};
const f=(x)=>x*(x*x-1)/6;
function dp(d,N){
 const a=new Uint8Array(N+1);a.fill(255);a[0]=0;
 for(let t=1,k=1;t<=N;t=t*(k+d)/k,k++)for(let n=t;n<=N;n++)if(a[n]>a[n-t]+1)a[n]=a[n-t]+1;
 return a;
}
function packets(N){
 let a=new Uint8Array(N+1), ts=[];
 for(let y=1;f(y)<=N;y++)ts.push(f(y));
 for(let m=1;4*f(m)<=N;m++){
  let S=new Set();for(let h=0;h<m;h++)for(let k=0;k<=h;k++)S.add(h*h+k*k);
  for(let Q of S){let n=4*f(m)+m*Q;if(n>N)continue;for(let z of ts){if(n+z>N)break;a[n+z]=1;}}
 }
 let c=0,max=0;for(let n=0;n<=N;n++)if(!a[n]){c++;max=n}return [c,max];
}
const N=1000000, a=dp(3,N),e=[];for(let i=0;i<=N;i++){assert(a[i]<=5);if(a[i]===5)e.push(i);}
assert(e.length===241&&e.at(-1)===343867);
const a4=dp(4,120000);assert(a4[64]===8&&a4.slice(0,64).every(x=>x<=7));

function sheets(N,ratios) {
 const flags=new Uint8Array(N+1),ts=[];
 for(let y=1;f(y)<=N;y++)ts.push(f(y));
 return ratios.map(r=>{
  let old=0;for(let n=0;n<=N;n++)old+=flags[n];
  for(let m=1;2*f(m)+2*f(r*m)<=N;m++){
   const base=2*f(m)+2*f(r*m), cap=Math.floor((N-base)/m), Qs=new Set();
   for(let h=0;h<m&&h*h<=cap;h++)
    for(let k=0;k<r*m&&h*h+r*k*k<=cap;k++)Qs.add(h*h+r*k*k);
   for(const Q of Qs){const u=base+m*Q;for(const z of ts){if(u+z>N)break;flags[u+z]=1;}}
  }
  let c=0,max=0;for(let n=0;n<=N;n++)if(!flags[n]){c++;max=n;}
  return [r,N+1-old-c,c,max];
 });
}

assert(JSON.stringify(sheets(N,[1,2,3,4,5,6,7,8,9,10]).map(a=>a.slice(2)))===
 JSON.stringify([[1239,999763],[181,875383],[86,77677],[64,77677],[51,56227],[42,28023],[39,28023],[34,28023],[31,27253],[30,27253]]));
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
const F=2n**32n+1n;
const A=65536n,B=1n,C=62264n,D=20449n;
for(const [x,y] of [[A,B],[C,D]]){
 assert(x*x+y*y===F&&gcd(x,y)===1n&&(x+y)%2n===1n);
 assert((x*x-y*y)**2n+(2n*x*y)**2n===F**2n);
}
assert(gcd(F,A*D+B*C)===641n&&gcd(F,A*D-B*C)===6700417n);
for(const q of [2,3,5,8,9,16,25,27,49,77,125,256]){
 for(const [g,k] of [[f,6],[(x)=>x*(2*x*x+1)/3,3]]){
  const seen=new Set();for(let j=0;j<k*q;j++)seen.add(g(j)%q);
  const sums=new Set();for(const x of seen)for(const y of seen)sums.add((x+y)%q);
  assert(sums.size===q);
  if(q===5)assert(seen.size<5);
 }
}
console.log("Fermat, simplex and Pollock certificates passed.");
