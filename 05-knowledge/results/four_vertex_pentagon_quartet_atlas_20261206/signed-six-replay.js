"use strict";
const assert=x=>{if(!x)throw Error("check failed")};
const odd=x=>{while(x%2===0)x/=2;return x;};
const B=[-7,-1,5], A=B.map(b=>15+b);
assert(""+A==="8,14,20"&&""+A.map(odd)==="1,7,5");
const U=x=>odd(3*x-1);
assert([1,3,5,7].map(U).join(",")==="1,1,7,5");
for(let x=3;x<200;x+=2)for(const j of [-1,0,1])assert(3*x+(-1+6*j)===3*(x+2*j)-1);
const tri=n=>n*(n+1)/2;
assert(tri(5)===15&&tri(15)===120);
const E=x=>(x*x+3)/4;
assert(E(11)===31&&E(31)===241);
for(let n=1;n<=1000;n++){const S=2*n+1;assert(E(S)===2*tri(n)+1);}
const sols=[];for(let u=1;u<6;u++)for(let v=1;v<6;v++){
 const a=(3+2**u)/(9-2**(u+v)), b=(3*a-1)/2**u;
 if(a>0&&b>0&&a%2===1&&b%2===1)sols.push([a,b,u,v]);
}
assert(JSON.stringify(sols)==="[[1,1,1,1],[5,7,1,2],[7,5,2,1]]");
if(typeof console!=="undefined")console.log("signed stencil, shortest two-cycle, and consecutive-edge carry verified");
