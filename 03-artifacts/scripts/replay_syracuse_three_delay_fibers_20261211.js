const assert=require('node:assert/strict');
for(let k=2;k<=12;k++){
 const m=3**k,t=3*((m+1)/2)%m,p=[1],f=new Map(),seen=new Set();
 for(let i=1;i<k;i++)p.push(p[i-1]*t%m);
 for(let a=0;a<k;a++)for(let b=a;b<k;b++)for(let c=b;c<k;c++){
  const x=(4*p[a]+2*p[b]+p[c])%m;
  assert.ok(!seen.has(x));seen.add(x);
  const y=x%(m/3);f.set(y,1+(f.get(y)||0));
 }
 const h=[...f.values()];
 assert.ok(h.every(x=>x<=3));
 assert.equal(h.filter(x=>x===2).length,(k-1)*(k-2)/2+2);
 assert.equal(h.filter(x=>x===3).length,k-2);
 console.log(k,seen.size);
}