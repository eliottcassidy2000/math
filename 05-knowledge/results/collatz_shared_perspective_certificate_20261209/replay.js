"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)};
const mod=(a,m)=>(a%m+m)%m;
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const inv=(a,m)=>{for(let i=0;i<m;i++)if(mod(a*i-1,m)===0)return i;throw Error('nonunit')};
const lcm=(a,b)=>a/gcd(a,b)*b;
function join([a,m],[b,n]){const g=gcd(m,n);if((b-a)%g)return null;const L=lcm(m,n);return [mod(a+m*mod((b-a)/g*inv(m/g,n/g),n/g),L),L]}
function observe(y,c,a,m){const g=gcd(c,m);if((a-y)%g)return null;return [mod(((a-y)/g)*inv(c/g,m/g),m/g),m/g]}
function chart(w){const d=2**w.length;let r;for(let x=1;x<=d;x++){let y=x,word='';for(const b of w){word+=y%2;y=y%2?(3*y+1)/2:y/2}if(word===w){r=x;break}}
 const a=[r],b=[d];for(const p of w){const y=a.at(-1);a.push(p==='1'?(3*y+1)/2:y/2);b.push(b.at(-1)*(p==='1'?3:1)/2)}return {a,b}}
function check(w,obs,upper,anchor,J){
 const {a,b}=chart(w),k=w.length;
 let c=[0,1];
 for(const [i,z,m] of obs){const e=observe(a[i],b[i],z,m);c=e&&c?join(c,e):null}
 for(let j=0;j<=J;j++){const Y=anchor*2**j,q=(Y-a[k])/b[k];
   const valid=Number.isInteger(q)&&q>=0&&Y<upper&&obs.every(([i,z,m])=>mod(a[i]+b[i]*q-z,m)===0);
   const compiled=!!c&&Y>=a[k]&&Y<upper&&mod(Y-a[k]-b[k]*c[0],b[k]*c[1])===0;
   assert(valid===compiled,'all views use same q');
 }
}
let tests=0;
for(let k=1;k<=7;k++)for(let a=0;a<2**k;a++){const w=a.toString(2).padStart(k,'0');
for(const m of [3,5,6,7,8,9]){check(w,[[0,a%7,7],[k-1,a%m,m],[k,(a+1)%3,3]],5000,1,15);tests+=16}}
const X=chart("110");assert(X.a.join()==='3,5,8,4'&&X.b.join()==='8,12,18,9','physical example');
const ex=[];for(let j=0;j<10;j++){const y=2**j,q=(y-4)/9;if(q>=0&&Number.isInteger(q)&&q%7===0&&(5+12*q)%5===1)ex.push([3+8*q,j+3])}
assert(JSON.stringify(ex)==='[[227,11]]','unique result');
console.log(JSON.stringify({tests,example:ex}));