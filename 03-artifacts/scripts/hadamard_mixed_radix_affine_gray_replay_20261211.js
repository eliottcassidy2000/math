'use strict';
const assert=require('node:assert/strict');
const gcd=(a,b)=>b?gcd(b,a%b):a;
const size=a=>a.reduce((x,y)=>x*y,1);
const prime=r=>{for(let p=2;p<=r;p++)if(r%p===0)return p;};
function matrices(r) {
  const k=r.length, P=size(r), answer=[];
  const choices=r.map(m=>r.map(n=>Array.from({length:gcd(m,n)},(_,a)=>a*m/gcd(m,n))));
  const A=r.map(()=>Array(k));
  function scan(position){
    if(position<k*k){
      const i=Math.floor(position/k),j=position%k;
      for(const a of choices[i][j]){A[i][j]=a;scan(position+1);}
      return;
    }
    const seen=new Set();
    for(let x=0;x<P;x++){
      let v=x;const d=r.map(m=>{let a=v%m;v=Math.floor(v/m);return a;});
      const y=r.map((m,i)=>d.reduce((s,z,j)=>s+z*A[i][j],0)%m).join(',');
      if(seen.has(y))return;
      seen.add(y);
    }
    let total=0, prior=1;
    for(let j=0;j<k;j++){
      const n=P/(prior*r[j])* (r[j]-1)+Number(j===k-1);
      total+=n*r.filter((m,i)=>A[i].slice(0,j+1).reduce((a,b)=>a+b,0)%m!==0).length;
      prior*=r[j];
    }
    answer.push(total);
  }
  scan(0);return answer;
}
function check(r,pure){
  const P=size(r), a=matrices(r), minimum=Math.min(...a);
  assert.equal(minimum===P,r.slice(1).every((m,j)=>m%r[j]===0));
  if(pure){
    const last=new Map();let prior=1,bound=0,ordered=true;
    for(const m of r){const p=prime(m);if(!last.has(p))bound+=P/prior;else if(last.get(p)>m)ordered=false;last.set(p,m);prior*=m;}
    assert.equal(minimum===bound,ordered);
  }
}
for(const r of [[2,3],[3,2],[2,3,2],[2,3,4],[4,3,2],[3,2,3],[2,9,3],[3,9,2],[2,2,2,3],[3,3,3],[2,4,8],[4,2,4],[2,3,2,3]])check(r,true);
for(const r of [[2,6],[6,2],[3,6],[4,6],[2,4,6],[2,2,6],[6,6]])check(r,false);
console.log('20 mixed-radix systems: exact automorphism minima satisfy both criteria');
