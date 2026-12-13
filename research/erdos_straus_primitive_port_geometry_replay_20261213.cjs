const assert = require("node:assert/strict");
const gcd=(a,b)=>b?gcd(b,a%b):a;
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true};
function leg(a,p){ let t=1; a%=p; if(!a)return 0;for(let k=0;k<(p-1)/2;k++)t=t*a%p;return t===1?1:-1 }
let cards=[0,0],covered=0;
for(let p=3;p<=251;p+=2) if(prime(p)){
 let ct=0;
 for(let x=Math.floor(p/4)+1;4*x<=3*p;x++){
  const a=4*x-p,b=x*p;
  for(let y=Math.max(x,Math.floor(b/a)+1);a*y<=2*b;y++){
   const den=a*y-b,num=b*y;
   if(num%den)continue;
   const z=num/den, m=[x,y,z].filter(x=>x%p===0), n=[x,y,z].filter(x=>x%p!==0);
   assert.ok(m.length===1||m.length===2);
   if(m.length===2){
    const d=gcd(m[0]/p,m[1]/p),u=m[0]/p/d,v=m[1]/p/d,g=gcd(d,u+v),t=d/g,w=(u+v)/g,h=g;
    assert.equal(p+w,4*t*u*v); assert.equal(n[0],t*u*v);
    assert.equal((4*t*h*u-1)*(4*t*h*v-1),4*t*h*h*p+1);
    if(p%4===1)assert.equal(leg(t*w,p),-1);
   }else{
    const d=gcd(n[0],n[1]),u=n[0]/d,v=n[1]/d,g=gcd(d,u+v),t=d/g,w=(u+v)/g,h=g;
    assert.equal(p*w+1,4*t*u*v); assert.equal(m[0],p*t*u*v);
    assert.equal((4*t*h*u-p)*(4*t*h*v-p),p*p+4*t*h*h);
    if(p%4===1)assert.equal(leg(t,p),-1);
   }
   ct++;cards[m.length-1]++;
  }
 }
 if(ct)covered++;
}
console.log({covered,cards});
const B=12;let M=1;for(let i=1;i<=B;i++)M=M*i/gcd(M,i);M*=4;
const w=19; let p=M+1;for(;p%w!==w-4||!prime(p);p+=M){}
const v=(p+w)/4;
assert.equal((v+1)%w,0);
const y=BigInt(p)*BigInt((v+1)/w), z=y*BigInt(v);
assert.equal(4n*BigInt(v)*y*z,BigInt(p)*(y*z+BigInt(v)*z+BigInt(v)*y));
console.log({B,M,w,p,v,witness:[String(v),String(y),String(z)]});
