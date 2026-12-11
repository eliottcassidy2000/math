'use strict';
function power(x,p){while(x>1&&x%p===0)x/=p;return x===1;}
function carries(i,j,p){while(i||j){if(i%p+j%p>=p)return true;i=Math.floor(i/p);j=Math.floor(j/p);}return false;}
let cases=0;
for(const p of [2,3,5,7,11,17,31])
 for(let k=2;k<=2048;k++){
  let nz=false;
  for(let j=0;3*j<=k-2;j++){
   const i=(k-2-3*j)/2;if(Number.isInteger(i)&&!carries(i,j,p)){nz=true;break;}
  }
  const vanishes=p===2?power(k+1,2):p===3?power(k,3):k===3;
  if(nz===vanishes)throw Error([p,k]);
  cases++;
 }
console.log({cases});
