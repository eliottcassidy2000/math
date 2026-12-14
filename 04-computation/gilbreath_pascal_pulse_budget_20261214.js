"use strict";
function powAbove(j){return 2**(Math.floor(Math.log2(j||1))+1-(j===0?1:0));}
function pulse(j,t){return (j&t)===j?1:0;}
function kth(j,k){let t=j,n=k-1,b=1;while(n){if(!(j&b)){if(n&1)t|=b;n>>>=1;}b*=2;}return t;}
function least(a){for(let i=1;i<=a.length;i++)if(a.length%i===0&&a.every((b,t)=>b===a[t%i]))return a.slice(0,i);}
function integrate(a,x){const b=[];for(let t=0;t<2*a.length;t++){b.push(x);x^=a[t%a.length];}return least(b);}
let checks=0,pays=0;
const all=[[[1]]];
for(let j=1;j<=11;j++)all.push(all[j-1].flatMap(a=>[integrate(a,0),integrate(a,1)]));
for(let j=0;j<all.length;j++){
 const L=powAbove(j), minima=new Uint16Array(3*L+1);minima.fill(65535);
 for(const a of all[j]){
  if(L%a.length)throw Error("period");
  let w=0;
  for(let t=0;t<3*L;t++){
   minima[t]=Math.min(minima[t],w);w+=a[t%a.length];checks++;
  }
  minima[3*L]=Math.min(minima[3*L],w);
 }
 let w=0;for(let t=0;t<=3*L;t++){
  if(minima[t]!==w)throw Error("minimum");w+=pulse(j,t);
 }
 for(let k=1;k<=30;k++){
  const t=kth(j,k);let w=0;
  for(let i=0;i<=t;i++)w+=pulse(j,i);
  if(w!==k||!pulse(j,t))throw Error("deposit");
  let x=k+1;for(let i=0;i<t;i++)x=Math.abs(x-pulse(j,i));
  if(x!==2||Math.abs(x-pulse(j,t))!==1)throw Error("quench");
  pays++;
 }
}
console.log({checks,pays});
