'use strict';
const a=require('node:assert/strict');
function ideals(r,X=r*r) {
 let s=[1n],M=r+1;
 for(let t=0;t<M;t++){
  const w=Array(t+2).fill(0n);
  for(let e=0;e<=t;e++){
   const d=t-e;w[e]+=s[e];
   if(e*e+(r-d)*(r-d)<=X)w[e+1]+=s[e];
  }
  s=w;
 }
 return s.reduce((u,v)=>u+v,0n);
}
function brute(r) {
 const pts=[];
 for(let x=0;x<=r;x++)for(let y=x;y<=r;y++)if(x*x+y*y<=r*r)pts.push([x,y]);
 const pred=pts.map(([x,y])=>pts.reduce((u,[v,w],j)=>u+((v<=x&&w<=y)?2**j:0),0));
 let n=0;
 for(let m=0;m<2**pts.length;m++)if(pred.every((s,j)=>!(m>>j&1)||(m&s)===s))n++;
 return BigInt(n);
}
for(let r=0;r<=5;r++)a.equal(ideals(r),brute(r));
for(const r of [4,8,16,32,64,128,256]){
 const s=ideals(r),M=r+1;
 a.equal(s<=3n*(1n<<BigInt(M-2)),true);
 console.log('radius',r,'ideal fraction numerator bits',s.toString(2).slice(0,32),'of 2^'+M);
}
function census(n){
 let y=[],i,j;
 for(i=0;i*i<=n/2;i++){j=Math.floor(Math.sqrt(n-i*i));if(i*i+j*j===n)y.push([i,j]);}
 return y;
}
function inventory(n){
 const ex=[];let z=n;
 for(let p=2;p<=z;p++)if(z%p===0){
  let t=0;while(z%p===0){t++;z/=p;}
  if(p%4===3&&t%2)return [0,0,0];
  if(p%4===1)ex.push(t);
 }
 const P=ex.reduce((s,e)=>s*(e+1),1),o=ex.filter(e=>e%2).length,F=+(o===0);
 return [(P+F)/2,F,+(o===1)];
}
for(let n=1;n<=5000;n++){
 const q=census(n),[N,F]=inventory(n);a.equal(q.length,N);a.equal(q.filter(([u,v])=>!u||u===v).length,F);
}
for(let n of [5,25,65,125,1105]) console.log('shell',n, JSON.stringify(census(n)),inventory(n));
console.log('Verified ideal counts and arithmetic shell controls.');
