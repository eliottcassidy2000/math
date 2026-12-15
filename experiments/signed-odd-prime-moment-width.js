const assert=require('node:assert/strict');
const mod=(x,p)=>((x%p)+p)%p;
const pow=(x,n,p)=>{let a=1;while(n--)a=a*x%p;return a;};
const check=(p,a,d,P,M)=> {
  const net=P.map((x,r)=>x-M[r]);
  for(let r=1;r<p;r++){
    assert.equal(mod(net[r]-a[r],p),0);assert(P[r]+M[r]>0);
  }
  assert(P[0]+M[0]>0);
  assert.equal(mod(net.reduce((s,x,r)=>s+x*pow(r,p,p*p),0)-d,p*p),0);
};
const sum=x=>x.reduce((a,b)=>a+b,0);
function one(p,a,d){
  const P=a.slice(),M=Array(p).fill(0), A=sum(a);
  const delta=mod(d-a.reduce((s,n,r)=>s+n*pow(r,p,p*p),0),p*p)/p;
  if(!delta||p*(p-1)-A>=p){
    M[0]=1; if(delta)P[delta]+=p;
  }else{
    const r=p-delta;
    const s=a[r]>=p-1?r:a.findIndex(x=>x>=p-1);
    assert(s>0);M[s]=1;P[s]+=1-p;P[0]=1;
    if(s!==r)P[(delta+s)%p]+=p;
  }
  assert(P.every(x=>x>=0));
  assert(sum(P)+sum(M)<=p*(p-1)+1);
  check(p,a,d,P,M);
}
function balanced(p,a,d){
  const P=Array(p).fill(0),M=Array(p).fill(0);
  const nz=Array.from({length:p-1},(_,j)=>j+1).filter(r=>a[r]!==p).sort((r,s)=>a[r]-a[s]);
  const k=Math.ceil(nz.reduce((s,r)=>s+p-a[r],0)/p);
  for(let i=0;i<nz.length;i++){
    const r=nz[i];if(i<k)P[r]=a[r];else M[r]=p-a[r];
  }
  for(let r=1;r<p;r++)if(a[r]===p)P[r]=M[r]=1;
  const delta=mod(d-P.reduce((s,x,r)=>s+(x-M[r])*pow(r,p,p*p),0),p*p)/p;
  if(delta)M[p-delta]+=p;P[0]=1;
  const cap=Math.ceil((p-1)*Math.max(1,(p*p-1)/(4*p)))+p;
  assert(sum(P)<=cap&&sum(M)<=cap);
  check(p,a,d,P,M);
}
let count=0;
for(const p of [3,5]){
  const a=[0];
  const f=()=>{if(a.length===p){
    for(let j=0;j<p;j++){
      const d=mod(a.reduce((s,x,r)=>s+x*r,0),p)+p*j;
      one(p,a,d);balanced(p,a,d);count++;
    }return;
  }
  for(let x=1;x<=p;x++){a.push(x);f();a.pop();}};
  f();
}
console.log({count});
