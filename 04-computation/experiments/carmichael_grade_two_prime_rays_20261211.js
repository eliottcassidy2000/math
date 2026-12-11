// node carmichael_grade_two_prime_rays_20261211.js
'use strict';
function prime(n){
 if(n===2)return true;if(n<2||n%2===0)return false;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;
}
function exact(m){
 const P=[];for(let d=1;d*d<=m;d++)if(m%d===0){if(prime(d+1))P.push(d+1);if(d*d!==m&&prime(m/d+1))P.push(m/d+1);}
 const out=[];
 function rec(i,t,y){
  if(i===P.length){if(t===1)out.push(y);return;}
  rec(i+1,t,y);let p=P[i],w=p-1,v=p;
  while(t%w===0){rec(i+1,t/w,y*v);w*=p;v*=p;}
 }
 rec(0,m,1);return out.sort((a,b)=>a-b);
}
function expected(p,a){
 const out=[],u=p**a,w=p*u;
 out.push(w,2*w);
 const q=(p-1)*u+1;if(prime(q))out.push(q,2*q);
 const z=(p-1)*u/2+1;if(prime(z))out.push(3*z,4*z,6*z);
 if(p===5)for(let i=1;i<a-i;i++){
   const x=2*5**i+1,y=2*5**(a-i)+1;if(prime(x)&&prime(y))out.push(x*y,2*x*y);
 }
 return out.sort((a,b)=>a-b);
}
let cnt=0,status={};for(let p of [5,13]){let h=[];for(let a=1;a<=8;a++){
 const m=(p-1)*p**a,got=exact(m),w=expected(p,a);
 if(got.join()!==w.join())throw Error([m,got,w]);h.push(got.length);cnt++;
}status[p]=h;}
const screen=(a)=>a%4===3||a%10===5||a%18===6||a%30===16||a%36===22;
let B=0,C=0;for(let i=1;i<=180;i++){if(screen(i))B++;if(i%2===0&&screen(i))C++;}
if(B!==74||C!==20)throw Error([B,C]);
console.log({cases:cnt,fiberCounts:status,weightTwoScreened:B,fullyScreenedEven:C});
