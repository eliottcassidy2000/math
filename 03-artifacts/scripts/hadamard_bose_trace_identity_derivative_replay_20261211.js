'use strict';
const mod=(x,p)=>(x%p+p)%p;
function ispow(k,p){while(k>1&&k%p===0)k/=p;return k===1;}
function invariant(k,p,t){
 let f=Array(k).fill(0);f[0]=1;
 for(let i=1;i<k;i++){
  for(let j=i;j>=0;j--)f[j]=mod(t*f[j]-(j?f[j-1]:0)+(j===0),p);
 }
 return f.every(x=>x===1);
}
let cases=0;
for(const p of [2,3,5,7,11,13,17,19])
 for(let t=p===2?1:0;t<p;t++)
  for(let k=1;k<=120;k++){
   const want=k===1||(p===2?ispow(k+1,2):((t===2&&ispow(k,p))||(p!==3&&t===p-1&&k===3)));
   if(invariant(k,p,t)!==want)throw Error([p,t,k]);
   cases++;
  }
console.log({cases});
