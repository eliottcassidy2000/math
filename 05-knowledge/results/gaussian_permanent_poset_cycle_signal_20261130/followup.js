'use strict';
const assert=require('node:assert/strict');
const V=n=>Array.from({length:n},(_,i)=>i);
const perms=a=>a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]];
const f=n=>V(n).reduce((a,j)=>a*(j+1),1);
let phase=0,bounds=0;
for(let n=1;n<=5;n++){
 const v=V(n),p=perms(v), masks=V(1<<n);
 const sets=masks.map(m=>v.filter(i=>m>>i&1));
 for(let seed=0;seed<32;seed++){
  const a=v.map(i=>v.map(j=>seed<4?BigInt(seed-1):BigInt((7*i+11*j+3*i*j+seed*(i+j+1))%13-6)));
  const b=a.flat().reduce((s,x)=>s+x*x,0n);
  for(let k=0;k<=n;k++){
   let t=0n;
   for(const r of sets)if(r.length===k)for(const c of sets)if(c.length===k){
    const h=perms(c).reduce((z,q)=>z+q.reduce((w,j,i)=>w*a[r[i]][j],1n),0n);t+=h*h;
   }
   const nk=BigInt(f(n)/f(n-k)), l=t*BigInt(n)**BigInt(2*k),r=nk**2n*b**BigInt(k);
   assert(l<=r);if(seed<4)assert(l===r);
  }
  bounds++;
 }
 if(n>4)continue;
 const sign=(z)=>[1,0,-1,0][(z+4000)%4];
 const group=new Map();
 for(const x of p)for(const y of p) {
  let code=0n,mult=1;
  for(const i of v){code+=1n<<BigInt(2*(i*n+x[i]));code+=1n<<BigInt(2*(i*n+y[i])); if(x[i]===y[i])mult*=2;}
  if(!group.has(code))group.set(code,[]);
  group.get(code).push([x,y,mult]);
 }
 for(let seed=0;seed<12;seed++){
  const w=v.map(i=>v.map(j=>seed<4?(i===0&&j===0?seed:0):((5*i+j+3*i*j+seed*(i+2*j+1))^(seed+j))%4));
  let wick=0,cycle=0;
  for(const g of group.values())for(const [x,y,mult] of g)for(const [,b] of g)
   wick+=mult*sign(v.reduce((s,i)=>s+w[i][y[i]]-w[i][b[i]],0));
  for(const x of p)for(const y of p){
   const inv=[];x.forEach((j,i)=>inv[j]=i);
   const seen=[];let a=1,b=0;
   for(const i of v)if(!seen[i]){
    let j=i,e=0;
    do{seen[j]=true;e+=w[j][y[j]]-w[j][x[j]];j=inv[y[j]];}while(j!==i);
    const re=1+sign(e),im=sign(e-1);[a,b]=[a*re-b*im,a*im+b*re];
   }
   cycle+=a;
  }
  assert(wick===cycle);
  if(seed<4)assert(n*cycle===((n+1)*n-(n-1)*(1-sign(seed)))*f(n)**2);
  phase++;
 }
}
console.log(bounds,'integer matrices tested through n=5, including flat extremizers');
console.log(phase,'exact phase masks through n=4: independent Wick vs cycle index, includes one-cell law');
