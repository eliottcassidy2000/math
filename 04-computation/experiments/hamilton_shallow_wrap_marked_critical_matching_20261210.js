"use strict";
const assert=(ok,msg)=>{if(!ok)throw Error(msg);};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const Z=Math.PI**2/6, zp=-.937548254315843754, G=.577215664901532861, z3=1.202056903159594285;
const target=(1+2*Math.log(2))/(8*Z)+(G/Z-zp/(Z*Z))/2+1/4-7*z3/(16*Z);
let companionCases=0;
for(const q of [1009,10007,100003])for(const B of [1,2,5]){
 const H=Math.floor(Math.sqrt(q/B)/3);
 for(let b=2;b<=H;b++)for(let j=1;j<=B*b;j++)if(gcd(b,j)===1){
  let u0=0;while((j*u0-q)%b)u0++;
  const A=B*b+j, u=u0+b*Math.ceil((q-A*u0)/(A*b)), v=(q-j*u)/b;
  const d=B*u-v;
  assert(Number.isInteger(v)&&v>0&&d>=0&&d<A,"exposed companion");
  assert(b*v+j*u===q,"basis determinant");
  assert(A*v<=B*q&&A*v>B*q-A*j,"count/work rounding");
  companionCases++;
 }
}
for(let h=1;h<=400;h++){
 let a=0;for(let j=1;2*j<=h;j++)if(gcd(j,h)===1)a+=2*j;
 let k=0;
 function mu(d){let m=1;for(let p=2;p*p<=d;p++)if(d%p===0){d/=p;m=-m;if(d%p===0)return 0;}return d>1?-m:m;}
 for(let d=1;d<=h;d++)if(h%d===0){
  const n=Math.floor(h/(2*d));
  k+=mu(d)*d*n*(n+1);
 }
 assert(k===a,"marked Dirichlet coefficients");
}
function actual(q,B,r){
 const P=[];for(let b=1;b<=q;b++){
  const w0=Math.ceil((r-B)*b/q),w1=Math.floor((r+B)*b/q);
  for(let w=w0;w<=w1;w++)P.push([q*w-r*b,b]);
 }
 P.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
 const H=[];
 for(let j=0;j<P.length;j++){
  const c=P[j];if(j&&c[0]===P[j-1][0])continue;
  while(H.length>=2){
   const a=H[H.length-2],b=H[H.length-1];
   if((b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])>=0)break;
   H.pop();
  }
  H.push(c);
 }
 const j=H.findIndex(a=>a[0]>=0);
 assert(j>0,"bracket");
 const [y,x]=H[j], [m,u]=H[j-1];
 if(y===0)return [q/x,0];
 assert(x*(-m)+u*y===q,"adjacent hull determinant");
 return [y-m,-y*m];
}
const grids=[];
for(const q of [103,503,1009,2003,4001]){
 let s=0;for(let r=1;r<=(q-1)/2;r++){
  const [c,w]=actual(q,1,r);
  s+=c*c*2*w/q;
 }
 grids.push({q,residual:2*s/(q*(q-1))-Math.log(q)/(4*Z)});
}
console.log(JSON.stringify({companionCases,coefficientChecks:400,target,grids}));
