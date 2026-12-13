"use strict";
function count(n,U,V,blue){
 let ans=1n;
 for(let s=2;s<n;s++){
  let k=n-s,m=blue?Math.ceil(k/2):k;
  const L=Array.from({length:m+1},()=>[0,0]),R=L.map(()=>[m,m]);
  const f=x=>blue?Math.min(x,k+1-x):x;
  for(let j=1;j<n;j++){
   let a=Math.max(1,j-s+1),b=Math.min(j,k);
   let l=Math.min(f(a),f(b)),r=blue&&a<=m&&m<=b?m:Math.max(f(a),f(b));
   for(let c=0;c<=1;c++){
    let t=(c?U:V)[j-1]; // U belongs to backward bit 1.
    if(t===s)L[r][c]=Math.max(L[r][c],l);
    else if(t>s)R[r][c]=Math.min(R[r][c],l-1);
   }
  }
  let v=new Map([["0,0",1n]]);
  for(let i=1;i<=m;i++){
   let next=new Map();
   for(let [key,w] of v){
    let x=key.split(",").map(Number);
    for(let c=0;c<=1;c++){
     let y=x.slice();y[c]=i;
     if(y.some((u,b)=>u<L[i][b]||u>R[i][b]))continue;
     let z=y.join(",");next.set(z,(next.get(z)??0n)+w);
    }
   }
   v=next;
  }
  ans*=[...v.values()].reduce((a,b)=>a+b,0n);
 }
 return ans;
}
const sums=[];
for(let n=3;n<=7;n++){
 let p=[];for(let i=1;i<=n;i++)for(let j=i+2;j<=n;j++)p.push([i,j]);
 let r=p.map(([i,j])=>p.findIndex(([a,b])=>a===n+1-j&&b===n+1-i));let census=new Map();
 for(let m=0;m<1<<p.length;m++){
  const U=Array(n-1).fill(n),V=U.slice();
  for(let k=0;k<p.length;k++){
   let [i,j]=p[k],A=m>>k&1?U:V;
   for(let q=i;q<j;q++)A[q-1]=Math.min(A[q-1],j-i);
  }
  let h=U.join(",")+";"+V.join(",");
  let v=census.get(h)??{a:0n,b:0n,U,V};
  v.a++;v.b+=BigInt(r.every((u,k)=>(m>>u&1)===(m>>k&1)));census.set(h,v);
 }
 for(const {a,b,U,V} of census.values()){
  if(count(n,U,V,false)!==a||count(n,U,V,true)!==b)throw Error(JSON.stringify([n,U,V]));
 }
 sums.push([n,census.size]);
}
console.log(sums);
