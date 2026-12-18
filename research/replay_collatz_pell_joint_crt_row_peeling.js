"use strict";
function clock(Pmax){
 const mul=([x,y],[z,t],p)=>[(x*z+6*y*t)%p,(x*t+y*z)%p];
 const pw=(e,p)=>{let b=[5,2],a=[1,0];for(;e;e>>=1,b=mul(b,b,p))if(e&1)a=mul(a,b,p);return a;};
 const test=(a,p)=>{let b=(p-1)/2,x=1;for(;b;b>>=1,a=a*a%p)if(b&1)x=x*a%p;return x===1;};
 const gcd=(a,b)=>b?gcd(b,a%b):a,ps=[]; for(let p=2;p<=Pmax;p++)if(!ps.some(q=>q*q<=p&&p%q===0))ps.push(p);
 const R=[];
 for(const p of ps){if(p<7)continue;const norm=p-(test(6,p)?1:-1);let o=norm;for(let q of ps){if(q>o)break;while(o%q===0&&pw(o/q,p).join()==="1,0")o/=q;}
 let gg=1;for(const q of [2,3,1523,1614721]){while(o%(gg*q)===0&&(q===2||q===3||gg%q!==0))gg*=q;}
 const idx=norm/o*gg, d=idx, left=BigInt(norm-4*d-2),eligible=left>0n&&left*left>BigInt(4*d-2)**2n*BigInt(p);
 R.push([p,norm,o,gg,d,eligible]);
 }return R;
}

const ff=n=>{let x=n,r=[];for(let p=2;p*p<=x;p++)if(x%p===0){let e=0;while(x%p===0){x/=p;e++;}r.push([p,e]);}if(x>1)r.push([x,1]);return r;};
function run(rows){
 let A=rows.map(([p,N,o,g,d])=>({p,N,h:N/d/((N/d)%2===0?2:1)}));A.forEach(o=>o.v=ff(o.h));
 let gone=[], rounds=[];
 for(;;){
  let regs=new Map();for(const o of A)for(const [q,e] of o.v){if(!regs.has(q))regs.set(q,new Map());let m=regs.get(q);m.set(e,(m.get(e)||0)+1);}
  const rest=[], begin=gone.length;
  for(const o of A){let hh=1;for(const [q,e] of o.v){const m=regs.get(q);let E=0;for(const [k,num] of m)if(k!==e||num>1)E=Math.max(E,k);hh*=q**Math.max(0,e-E);}
   const D=o.N/hh,G=(D%2)?D:D-1,B=(o.N===o.p-1&&!(D%2))?2:0,L=o.N-2*D-B;
   if(L>0&&BigInt(L)**2n>BigInt(2*G)**2n*BigInt(o.p))gone.push([o.p,hh,o.h]);else rest.push(o);
  }
  rounds.push(gone.length-begin);if(rest.length===A.length)break;A=rest;
 }
 return [gone,A.length,rounds];
}
const rows=clock(30000), [drop,left,rounds]=run(rows);if(rows.length!==3242||drop.length!==312||left!==2930||rounds.join()!=="312,0")throw Error(JSON.stringify(rounds));
if(drop.filter(r=>r[1]===r[2]).length!==296||drop.some(r=>r[0]===8191||r[0]===17443)||!drop.some(r=>r.join()==="13007,929,6503"))throw Error("joint bank");
