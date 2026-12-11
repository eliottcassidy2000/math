'use strict';
const assert=require('node:assert/strict');
const val=(x,p,a)=>{let k=0;while(k<a&&x%p===0){k++;x/=p;}return k;};
let checked=0;
for(const [p,maxA] of [[2,5],[3,3],[5,2],[7,2]])for(let b=1;b<=maxA;b++){
 const m=p**b;let late=0;
 for(let i=0;i<m;i++)for(let j=0;j<m;j++)for(let k=0;k<m;k++){
  const e=Math.min(val(i,p,b),val(j,p,b),val(k,p,b));
  const flag=e===b || (i*k-j*j)%p**(b+e)===0;
  if(flag)late++;
  if(flag&&m<=9){
   let exists=false;
   for(let x=-Math.floor(m/2);x<=Math.floor(m/2)&&!exists;x++)for(let y=-Math.floor(m/2);y<=Math.floor(m/2);y++){
    if((x%p||y%p)&&16*(x*x+y*y)<=9*m*m&&(i*x+j*y)%m===0&&(j*x+k*y)%m===0){exists=true;break;}
   }
   assert(exists);
  }
  checked++;
 }
 assert.equal(late*m,m**3);
}
console.log(checked+' symmetric matrices, exact late tail and shallow visible-digit checks');
