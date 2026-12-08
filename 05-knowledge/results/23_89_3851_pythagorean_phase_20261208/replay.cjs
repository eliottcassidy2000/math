
"use strict";
const eq=(x,y)=>{if(String(x)!==String(y))throw Error(String(x)+" != "+String(y));};
function pow(b,k,m){let x=1n;for(;k;k>>=1n,b=b*b%m)if(k&1n)x=x*b%m;return x;}
function v(n,p){let a=0;while(n%p===0n){n/=p;a++;}return a;}
const p=23n;
eq(3n**11n-2n**11n,23n**2n*331n);eq((2n**11n-1n)/23n,89n);eq((3n**11n-1n)/46n,3851n);
eq(pow(2n,11n,529n),461n);eq(pow(3n,11n,529n),461n);
for(const m of [1n,2n,3n,5n,23n,46n,529n]){
 const a=pow(2n,11n*m,23n**8n),b=pow(3n,11n*m,23n**8n);
 eq(v(a-1n,p),1+v(m,p));eq(v(b-1n,p),1+v(m,p));eq(v(b-a,p),2+v(m,p));
}
eq(2*3851+23-166*46,89);
const tr=(a,b)=>[a*b,(b*b-a*a)/2,(b*b+a*a)/2];
eq(tr(23,89).join(),[2047,3696,4225].join());
eq(tr(23,3851).join(),[88573,7414836,7415365].join());
function orb(q){let R=[];for(let x=q;!R.includes(x);x=2*x%23)R.push(x);return R;}
const O1=orb(10),O2=orb(13);eq([O1.length,O2.length,new Set([...O1,...O2]).size].join(),"11,11,22");
eq(O1.map(x=>x*x%23).join(),O2.map(x=>x*x%23).join());
eq(3851%89,24);eq(3**11%89,37);eq(37**2%89,34);eq(34**2+1,13*89);eq(2*23*24+1,1105);
console.log("PASS: relative 23-adic lift, primitive triples, folded doubling orbits and the modulo-89 carry");
