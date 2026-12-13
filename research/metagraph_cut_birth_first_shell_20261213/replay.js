"use strict";
const row=[];
function bin(n,k){let v=1;for(let i=1;i<=k;i++)v=v*(n-i+1)/i;return Math.round(v)}
for(let n=3;n<=7;n++){
 const pairs=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)pairs.push([i,j]);
 const m=pairs.length,ell=n-2,h=Math.ceil(ell/2),O=Math.floor((n-1)**2/4),top=(1<<m)-1;
 const i2=pairs.map(([i,j],k)=>j-i===2?k:-1).filter(x=>x>=0);
 const refl=pairs.map(([i,j])=>pairs.findIndex(([a,b])=>a===n-1-j&&b===n-1-i));
 let all=Array(ell).fill(0),blue=all.slice(),blind=0;
 function life(c){
  const t=Array(n-1).fill(n);
  for(let k=0;k<m;k++)if(c>>k&1){let [i,j]=pairs[k];for(let p=i;p<j;p++)t[p]=Math.min(t[p],j-i)}
  return t;
 }
 for(let c=0;c<=top;c++){
  let d=top^c;if(c>d)continue;
  const X=life(c),Y=life(d);let j=0;
  let u=+(X[0]===2);if(u!==(c>>i2[0]&1))throw Error("first");
  for(let k=1;k<n-2;k++){
   if(X[k]===2&&Y[k]===2){u^=1;j++}
   if(u!==(c>>i2[k]&1))throw Error("inverse");
  }
  if(X.some((v,i)=>v!==2&&Y[i]!==2))throw Error("duality");
  all[j]++;
  if(refl.every((v,i)=>(c>>i&1)===(c>>v&1)))blue[j]++;
 }
 for(let j=0;j<ell;j++){
  if(all[j]!==2**(m-ell)*bin(ell-1,j))throw Error("all");
  const b=j%2?0:2**(O-h)*bin(h-1,j/2);if(blue[j]!==b)throw Error("blue");
 }
 if(n>=5){
  let l=pairs.findIndex(([i,j])=>i===0&&j===3),r=pairs.findIndex(([i,j])=>i===n-4&&j===n-1);
  for(let c=0;c<=top;c++){
   if(!i2.every((v,k)=>(c>>v&1)===(k%2)))continue;
   if(!(c>>l&1)|| (c>>r&1)!==1-((ell-1)%2))continue;
   if(life(c).some(x=>x>3)||life(top^c).some(x=>x>3))throw Error("blind");
   blind++;
  }
  if(blind!==2**(m-n))throw Error("count blind");
 }
 row.push([n,all,blue,blind]);
}
console.log(row);
