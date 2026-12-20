#!/usr/bin/env node
"use strict";
// Cap-seven nine-transition word 765154515673, both optimal ten-prime
// (minimum-modulus) classes, forward and reversed, 10^19 < start <= 10^20.
// The two classes are characterized at:
// https://github.com/eliottcassidy2000/math/blob/009599c3288c0b98bfa8a8be2143aca790498171/research/littlewood-gilbreath-cap-seven-guard-count-and-size-frontier.md
// The inclusive earlier interval is handled by:
// https://github.com/eliottcassidy2000/math/blob/fce14ae8cb8daae43e04edfe8657dd671fa96e98/research/lagrange-cap-seven-minimum-modulus-guards-height-1e19.md
// First solve a+Mk+offset=0 modulo each small prime on the lift index.
// For survivors, a failed Fermat congruence certifies compositeness;
// passing is not used as a primality test. Does not exclude other phases.
const Z=[0];for(const g of "765154515673")Z.push(Z.at(-1)+2*+g);
const R=[1003093216403n,1288301476223n], M=1889753189610n, H=10n**20n,lo=10n**19n+1n;
const lim=30000, flag=new Uint8Array(lim+1), P=[];
for(let p=2;p<=lim;p++)if(!flag[p]){P.push(p);if(p*p<=lim)for(let j=p*p;j<=lim;j+=p)flag[j]=1;}
function norm(x,p){return (x%p+p)%p;}
function inv(a,p){let x=1,y=0;for(let b=p;b;){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}return norm(x,p);}
function power(b,n,q){let a=1n;for(;n;n>>=1n){if(n&1n)a=a*b%q;b=b*b%q;}return a;}
const sum=[];
for(const rev of [false,true]){
 const S=rev?Z.map(z=>110-z).reverse():Z;
 for(const r of R){
  const a=rev?((-r-110n)%M+M)%M:r, F=Number((lo-a+M-1n)/M), T=Number((H-a)/M)+1;
  const Q=[];
  for(const p of P){const d=Number(M%BigInt(p)),c=Number(a%BigInt(p));if(!d){if(S.some(z=>(c+z)%p===0))throw Error("guard unsafe");continue;}const u=inv(d,p);Q.push([p,[...new Set(S.map(z=>norm((-c-z)*u,p)))]]);}
  const pool=new Uint8Array(1250000),left=[],fail=[];
  for(let k=F;k<T;k+=pool.length){
    const n=Math.min(T-k,pool.length);pool.fill(0,0,n);
    for(const [p,B] of Q){const v=k%p;for(const x of B){let j=x-v;if(j<0)j+=p;for(;j<n;j+=p)pool[j]=1;}}
    for(let j=0;j<n;j++)if(!pool[j]){
      const N=a+M*BigInt(k+j);let f=null;
      for(const x of S){const q=N+BigInt(x),w=power(2n,q-1n,q);if(w!==1n){f=[String(N),x,String(w)];break;}}
      if(f)fail.push(f);else left.push(String(N));
    }
  }
  sum.push({rev,phase:String(a),n:T-F,nFail:fail.length,fail,left});
 }
}
const stats=sum.map(x=>[x.n,x.nFail,x.left.length]);
if(JSON.stringify(stats)!=="[[47625267,12,0],[47625267,12,0],[47625267,20,0],[47625266,12,0]]")
  throw Error(JSON.stringify(stats));
console.log(JSON.stringify(sum,null,2));
