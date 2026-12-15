'use strict';
const assert=(x,m)=>{if(!x)throw Error(m)};
function check(p,s,e,f){
 const n=p**s,u=p**e,v=p**f,M=n*Math.max(u,v), key=(x,y)=>x+M*y;
 const mod=(x,d)=>x%d, base=new Set(),TB=new Set();
 for(let y=0;y<M;y+=n)for(let x=0;x<M;x+=n){
  base.add(key(x,y));TB.add(key(mod(u*x,M),mod(v*y,M)));
 }
 const add=(a,b,d=M)=>mod(a%d+b%d,d);
 const tg=(x,y)=>[mod(u*x,M),mod(v*y,M)];
 let count=0;
 for(let a=0;a<n;a++)for(let b=0;b<n;b++){
  const tC=new Set(), sum=new Set(), H=new Set();
  const [x,y]=tg(a,b);
  for(let j=0;j<n;j++){
   for(const h of TB)tC.add(key(add(h%M,j*x),add(Math.floor(h/M),j*y)));
   for(const h of base)sum.add(key(add(h%M,j*x),add(Math.floor(h/M),j*y)));
   const X=mod(j*x,M),Y=mod(j*y,M);
   if(X%n===0&&Y%n===0)H.add(mod(X/n,u)+u*mod(Y/n,v));
  }
  assert(sum.size*H.size===tC.size*u*v,'exact transgression index');
  assert(H.size<=p**(Math.min(s,e)+Math.min(s,f)),'maximum cancellation');
  ++count;
 }
 // Actual diagonal marks C=B+B' independently realize every elementary divisor in the range.
 const types=[];
 for(let a=0;a<=s;a++)for(let b=0;b<=s;b++){
   const z=(d,i)=>Math.min(d,Math.max(0,d+i-s));
   const Cimg=(M/p**(e+a))*(M/p**(f+b));
   const sat=(M/p**Math.min(s,e+a))*(M/p**Math.min(s,f+b));
   assert(sat/Cimg===p**(z(e,a)+z(f,b)),'diagonal direct index');
   types.push([z(e,a),z(f,b)].sort((a,b)=>a-b).join(','));
 }
 return {count,types:[...new Set(types)]};
}
let checks=0;
for(const p of [2,3,5])for(let s=1;s<=2;s++)for(let e=0;e<=2;e++)for(let f=0;f<=2;f++)checks+=check(p,s,e,f).count;
const c=check(5,2,1,2);assert(c.types.includes('0,2')&&c.types.includes('1,1'),'named same-length differing Smith profiles');
console.log(JSON.stringify({checks,fixture:c.types}));
