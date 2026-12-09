"use strict";
const assert=(t,m)=>{if(!t)throw Error(m)};
const alpha=Math.log(2)/Math.log(3),h=-alpha*Math.log2(alpha)-(1-alpha)*Math.log2(1-alpha);
const table=[];
for(let k=1;k<=17;k++){
 let actual=0,prefix=0,seen=new Set();
 for(let n=2**k;n<2**(k+1);n++){
 let x=n,o=1,d=1,b=0,w=0,r1=true,r2=true,r3=true;
 for(let j=0;j<k;j++){
 const odd=x%2;w=2*w+odd;
 if(odd){o*=3;b=3*b+d}
 d*=2;x=odd?(3*x+1)/2:x/2;
 assert(x*d===o*n+b,'affine recursion');
 r1&&=x>=n;r2&&=o>=d;r3&&=(d-o)*n<=b;
 }
 assert(r1===r3,'exact height cap');
 assert(r1===r2,'dyadic scale agreement');
 seen.add(w);actual+=r1;prefix+=r2;
 }
 assert(seen.size===2**k,'complete parity chart');
 table.push([k,actual,prefix]);
}
for(let j=1;j<=500;j++){
 const D=1n<<BigInt(j);let O=1n;
 while(O*3n<D)O*=3n;
 assert(3n*(D-O)>BigInt(j),'tested first possible deficit');
}
console.log(JSON.stringify({entropy:h,table,gapCheckThrough:500}));