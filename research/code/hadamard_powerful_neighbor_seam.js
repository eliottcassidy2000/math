// Exact outward interval certificate for joint powerful-part attraction ratios.
// Run: node hadamard_powerful_neighbor_seam.js
"use strict";
const S=10n**24n;
const C=n=>[BigInt(n)*S,BigInt(n)*S];
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]];
const sub=(a,b)=>[a[0]-b[1],a[1]-b[0]];
const mul=(a,b)=>{
  if(a[0]<0n||b[0]<0n)throw Error("negative product");
  return [a[0]*b[0]/S,(a[1]*b[1]+S-1n)/S];
};
const div=(a,b)=>{
  if(a[0]<0n||b[0]<=0n)throw Error("bad division");
  return [a[0]*S/b[1],(a[1]*S+b[0]-1n)/b[0]];
};
const pow=(a,k)=>{let z=C(1);while(k--)z=mul(z,a);return z;};
const root=(p,r)=>{
  let lo=0n,hi=S;const sr=S**BigInt(r);
  while(hi-lo>1n){let m=(hi+lo)/2n;if(BigInt(p)*m**BigInt(r)<=sr)lo=m;else hi=m}
  return [lo,hi];
};
const one=C(1);
const val=(p,r,h)=>h<r?one:mul(pow(C(p),h),pow(root(p,r),h));
function tail(p,r,h){
  const q=root(p,r),pp=div(one,C(p)),u=sub(one,pp);
  let z=C(0);
  for(let t=h+1;t<r;t++)z=add(z,mul(u,pow(pp,t)));
  return add(z,div(mul(u,pow(q,Math.max(r,h+1))),sub(one,q)));
}
function M(p,r){const pp=div(one,C(p));return add(sub(one,pow(pp,r)),tail(p,r,r-1));}
function J(p,r,s,h){
  const pp=div(one,C(p)),u=sub(one,pp);let z=C(0);
  for(let t=0;t<h;t++)z=add(z,mul(mul(u,pow(pp,t)),mul(val(p,r,t),val(p,s,t))));
  const x=val(p,r,h),y=val(p,s,h),q2=p===2?C(0):sub(one,mul(C(2),pp));
  return add(add(z,mul(mul(q2,pow(pp,h)),mul(x,y))),add(mul(x,tail(p,s,h)),mul(y,tail(p,r,h))));
}
const P=10000,primes=[];
for(let p=2;p<=P;p++)if(primes.every(q=>q*q>p||p%q))primes.push(p);
for(const [r,s,ds] of [[2,2,[1,4]],[2,3,[1,4,8]],[3,3,[1,8]],[3,4,[1,8]]]){
  let baseline=one;
  for(const p of primes)baseline=mul(baseline,div(J(p,r,s,0),mul(M(p,r),M(p,s))));
  for(let d of ds){
    let z=baseline,n=d;
    for(let p of primes){
      if(p>n)break;
      let h=0;while(n%p===0){n/=p;h++}
      if(h)z=mul(z,div(J(p,r,s,h),J(p,r,s,0)));
    }
    const u=mul(z,[S-BigInt(r*s)*S/BigInt(P),S]);
    const attractive=d!==1&&!(r===2&&s===3&&d===4);
    if(attractive?u[0]<=S:u[1]>=S)throw Error("uncertified sign");
    console.log(r,s,d,u[0].toString(),u[1].toString(),"scale",S.toString());
  }
}
