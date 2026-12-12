import assert from 'node:assert/strict';
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a/gcd(a,b)*b;
const mod=(x,m)=>(x%m+m)%m;
const inv=(x,m)=>Array.from({length:m},(_,j)=>j).find(j=>j*x%m===1);
const f=(u,v)=>(1+Math.cos(2*Math.PI*u)+Math.cos(2*Math.PI*v))/3;
let kernel=0, dp=0, aliases=0, harmonic=0;
for(const sizes of [[1,1,3],[1,3,5],[1,9,45],[3,5,7,1,1],[7,9,11]]){
  const D=sizes.reduce(lcm,1), n=sizes.length, w=sizes.flatMap(d=>Array(d).fill(D/d));
  const a=sizes.flatMap((d,i)=>Array.from({length:d},(_,j)=>[i,j]));
  const s=(k,i,j)=>i===j?0:(mod(j-i,k)<=k/2?1:-1);
  for(const [i,j] of a){
    assert.equal(a.reduce((t,[x,y],k)=>t+w[k]*(i===x?s(sizes[i],j,y):s(n,i,x)),0),0); kernel++;
  }
  for(const m of [8,16,32]){
    const ws=w.map(x=>x*inv(D,m)%m);
    let P=Array(m).fill(0n); P[0]=1n;
    for(const h of ws) P=P.map((v,j)=>4n*v+P[mod(j-h,m)]+P[(j+h)%m]);
    assert.equal(P.reduce((a,b)=>a+b),6n**BigInt(ws.length));
    for(let z=0;z<m;z++){
      const c=P.reduce((sum,v,j)=>sum+Number(v)/6**ws.length*Math.cos(2*Math.PI*z*j/m),0);
      const b=ws.reduce((t,h)=>t*f(z*h/m,0),1);
      assert.ok(Math.abs(b-c)<2e-12);dp++;
    }
  }
}
for(const m of [2,4,8,16,32,64,128,256,512,1024])for(let x=-6;x<=6;x++)for(let y=-6;y<=6;y++){
  const L=m%45, a=inv(L,45);
  // On the G=15 support, size 9 contributes phase 5/3, and size 45 phase 1/3.
  assert.ok(Math.abs(f(5*a*x/3,5*a*y/3)**45-f(a*x/3,a*y/3)**45)<1e-12);aliases++;
}
const A=2-Math.sqrt(3);
for(let d=3;d<100;d+=2) for(let p=1;p<=d/2;p++)if(gcd(p,d)===1){
  const b=Array.from({length:d},(_,x)=>Math.log(f(p*x/d,0)));
  const c=b.reduce((sum,v,x)=>sum+v*Math.cos(2*Math.PI*p*x/d),0)/d;
  assert.ok(Math.abs(c-A)<=A*A/(1-A));harmonic++;
}
console.log({kernel,dp,aliases,harmonic});
