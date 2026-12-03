"use strict";
const A=require("node:assert/strict");
const T=n=>n*(n+1)/2,H=n=>n*(2*n-1),Te=n=>n*(n+1)*(n+2)/6;
const C=t=>(t*t+1)/2,E=t=>(t*t-1)/2;
function gcd(a,b){return b?gcd(b,a%b):a;}
function oddLeg(t){let P=[];for(let u=1;u*u<t;u+=2){if(t%u||gcd(u,t/u)!==1)continue;const v=t/u;P.push([(v*v-u*u)/2,(v*v+u*u)/2,u,v]);}return P;}
A.deepEqual(oddLeg(21),[[220,221,1,21],[20,29,3,7]]);
A.equal(H(1),1);A.equal(H(2),6);A.equal(T(10),55);
A.equal(Te(4),20);A.equal(Te(10),220);
const integral=[],splice=[];
for(let r=3;r<=9999;r+=2){
 const u=r-2,v=r+2,t=r*r-4,d=(r*r+3)/4,x=T((r-3)/2),y=T((r+1)/2);
 A.equal(gcd(u,v),1);A.equal(y-x,r);A.equal(y+x,d);
 A.equal(t*t+(4*r)**2,(r*r+4)**2);
 A.equal(E(t)% (4*r)===0,15%r===0);
 if(15%r===0)integral.push([r,d,t,E(t)/(4*r)]);
 const v0=2*t-1, a=Math.floor(Math.sqrt(v0));
 if(a*a===v0)splice.push([a,r,t]);
 const bothHex=(u%4===3&&v%4===3);
 A.equal(bothHex,r%4===1);
 if(bothHex){
  const k=(r-1)/4;
  A.equal((4*r)/4,H(k+1)-H(k));A.equal(d,H(k+1)+H(k));
 }
}
A.deepEqual(integral,[[3,3,5,1],[5,7,21,11],[15,57,221,407]]);
A.deepEqual(splice.slice(0,3),[[3,3,5],[21,15,221],[123,87,7565]]);
let a=3n,b=3n;
for(let j=0;j<100;j++){
 A.equal(a*a-2n*b*b,-9n);A.equal((a*a+1n)/2n,b*b-4n);A.equal(b%4n,3n);
 [a,b]=[3n*a+4n*b,2n*a+3n*b];
}
for(let k=1;k<100;k++){A.equal(H(k),T(2*k-1));A.equal(T(2*k)-H(k),2*k);A.equal(H(k+1)-T(2*k),2*k+1);}
console.log({for21:oddLeg(21),integral,splice:splice.slice(0,5)});