"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)};
const mod=(a,m)=>(a%m+m)%m;
function gcd(a,b){return b?gcd(b,a%b):a}
function inv(a,m){for(let j=0;j<m;j++)if(a*j%m===1)return j;if(m===1)return 0;throw Error('unit')}
function jac(a,n){let v=1;a%=n;while(a){while(a%2===0){a/=2;if(n%8===3||n%8===5)v=-v}if(a%4===3&&n%4===3)v=-v;[a,n]=[n%a,a]}return n===1?v:0}
let rows=0,profiles=0,cells=0;
for(let m=3;m<=151;m+=2){
 let h=(m-1)/2,tri=x=>x*(x+1)/2;
 const G=Array.from({length:h+1},()=>Array(h+1).fill(0));
 for(let a=1;a<=h;a++){
  const d=gcd(a,m),N=m/d,w=(N-1)/2;
  let sign=0,carry=0;
  const cnt=Array(h+1).fill(0);
  for(let b=1;b<=h;b++){
   const r=mod(a*b+h,m)-h,q=(a*b-r)/m;
   sign+=+(r<0);carry+=q;cnt[Math.abs(r)]++;
   if(a<=b){G[a-1][b]=+(r<0);G[b][a-1]=q%2}
   assert(((q%2+Math.abs(r)%2)%2)===(a*b)%2,'two channels');cells++;
  }
  assert(cnt[0]===(d-1)/2&&Array.from({length:w},(_,j)=>cnt[d*(j+1)]).every(x=>x===d),'zero/magnitude orbits');
  assert(mod(carry,2)===mod(a*tri(h)-d*tri(w),2),'carry row');
  assert((sign%2?-1:1)===((d-1)/2*w%2?-1:1)*jac(a/d,N),'sign row');rows++;
 }
 for(let a=1;a<=h;a++)for(let b=a;b<=h;b++){
  const r=mod(a*b+h,m)-h;assert(G[a-1][b]===+(r<0)&&G[b][a-1]===((a*b-r)/m)%2,'packed two channels')
 }
}
for(let m=3;m<=151;m+=2){
 let p=1,u=m;while(u%3===0){p*=3;u/=3}
 let s=0;for(let z=p;z>1;z/=3)s++;
 const L=s+u-1, a=3*inv(4,m)%m;let w=1%m,R=new Set([0]);
 for(let j=0;j<L;j++){R=new Set([...R,...[...R].map(z=>mod(z+w,m))]);w=w*a%m}
 assert(R.size===2**s*u,'exact fixed-slope CRT');
 profiles++;
}
console.log(JSON.stringify({rows,cells,profiles}));