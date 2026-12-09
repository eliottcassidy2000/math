"use strict";
const assert=(x,label)=>{if(!x)throw Error(label);};
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a;};
const mod=(a,m)=>(a%m+m)%m;
function signature(){
 for(let a=2n;a<=45n;a++)for(let b=a;b<=45n;b++)for(let c=b;c<=45n;c++){
  const delta=a*b*c-a*b-b*c-a*c;
  if(delta>0n)assert(42n*delta>=a*b*c,"triangle bound");
  if(delta===1n)assert(a===2n&&b===3n&&c===7n,"unit numerator");
 }
}
function chambers(){
 for(let k=1n;k<=12n;k++){
   const m=42n**k,j=k===1n?2n:1n,a=m/2n-j,c=m/2n+j;
   assert(a>0n&&c>a&&gcd(a,c)===1n&&mod(a+c,m)===0n,"exact lift");
   if(k<=2n)for(let d=1n;d<c;d++){
     const r=mod(-d,m);
     assert(r===0n||r>=d||gcd(r,d)!==1n,"earlier lift");
   }
 }
 for(let b=4n;b<=1000n;b++){
  const m=b*b-3n*b+1n;
  assert(gcd(b*(b-1n),m)===1n&&mod(b*(b-2n)-(b-1n),m)===0n,"sharp overlap");
 }
}
function factor(n){
 const out=[];for(let p=2n;p*p<=n;p++)if(n%p===0n){
  let v=0n;while(n%p===0n){n/=p;v++}out.push([p,v]);
 }
 if(n>1n)out.push([n,1n]);return out;
}
function weights(){
 let count=0;
 for(let c=2n;c<=180n;c++)for(let a=1n;a<c;a++)if(gcd(a,c)===1n){
   let rad=1n,plus=1n,minus=1n;const abc=[a,c-a,c],e=[2n,3n,7n];
   abc.forEach((x,i)=>factor(x).forEach(([p,v])=>{
      rad*=p;const t=42n-v*(42n/e[i]);
      if(t>0n)plus*=p**t;else minus*=p**(-t);
   }));
   assert(rad**42n*minus===a**21n*(c-a)**14n*c**6n*plus,"defect identity");
   count++;
 }
 return count;
}
signature();chambers();console.log({primitiveTriples:weights(),status:"all checks passed"});

// Independent finite monodromy checks in characteristics 3 and 7.
function transport(p,s,r,projective){
 const I=[1,0,0,1],mod=x=>(x%p+p)%p;
 const mul=([a,b,c,d],[e,f,g,h])=>[mod(a*e+b*g),mod(a*f+b*h),mod(c*e+d*g),mod(c*f+d*h)];
 const key=a=>projective?[a.join(","),a.map(x=>mod(-x)).join(",")].sort()[0]:a.join(",");
 const order=a=>{let q=I;for(let i=1;i<=168;i++){q=mul(q,a);if(key(q)===key(I))return i;}};
 const queue=[I], seen=new Set([key(I)]);
 for(let i=0;i<queue.length;i++)for(const x of [s,r]){
  const q=mul(queue[i],x),k=key(q);if(!seen.has(k)){seen.add(k);queue.push(q);}
 }
 return [order(s),order(r),order(mul(s,r)),queue.length];
}
assert(transport(3,[0,1,1,0],[1,1,0,1],false).join()==="2,3,8,48","solvable control");
assert(transport(7,[0,6,1,0],[0,6,1,1],true).join()==="2,3,7,168","Hurwitz frame");
