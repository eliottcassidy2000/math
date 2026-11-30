'use strict';
const A=require("node:assert/strict");
function sigma(n){
 let s=0;for(let d=1;d*d<=n;d++)if(n%d===0)s+=d*d===n?d:d+n/d;
 return s;
}
function D(n){return sigma(n)-2*n;}
for(let m=1;m<120;m+=2)for(let a=0;a<=7;a++){
 const n=2**a*m;
 A.equal(D(n),(2**(a+1)-1)*(sigma(m)-m)-m);
 A.equal(D(2*n),2*D(n)+sigma(m));
}
for(const [a,q,n] of [[2,5,20],[3,13,104],[4,29,464],[5,61,1952]]){
 A.equal(q,2**(a+1)-3);A.equal(2**a*q,n);
 A.equal(D(n),2);A.equal(n%2,0);
}
const lt=(a,b,c,d)=>BigInt(a)*BigInt(d)<BigInt(c)*BigInt(b);
const target=m=>[4*m+2,3*m];
const below=(a,b,m)=>lt(a,b,...target(m));
const above=(a,b,m)=>lt(...target(m),a,b);
A(above(13,9,45));
A(lt(7*11,6*10,4,3));A(lt(5*17,4*16,4,3));
A(above(3906*183,3125*169,245));A(above(6*57,5*49,245));
A(lt(6*11,5*10,4,3));
A(above(781*14,625*13,325));A(above(31*183,25*169,325));
A.equal(D(650),2);
for(let k=0;k<120;k++){
 const q=(1n<<BigInt(k))-3n;
 A.equal(q%5n===0n,k%4===3);
 A.equal(q%11n===0n,k%10===8);
}
const B=sigma(25), L=B-25;A.equal((3*B-2)/(25-3*L),13);
console.log({verifiedDyadicRows:60,primeSeeds:[20,104,464,1952],depthOneTwoOddPrimes:650});
