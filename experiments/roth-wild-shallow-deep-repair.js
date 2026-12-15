const assert=require('node:assert/strict');
const mod=(a,m)=>((a%m)+m)%m;
function vp(n,p){ if(n===0n)return Infinity;let t=0;while(n%p===0n){n/=p;t++}return t; }
function charge(p,k,e,ys){
  const E=Array(ys.length+1).fill(0n); E[0]=1n;
  for(const y of ys)for(let j=ys.length;j>0;j--)E[j]+=y*E[j-1];
  return Math.max(0,...E.slice(1).map((x,i)=>k-1-vp(BigInt(i+1),p)-(i+1)*e-vp(x,p)));
}
function produce(p,u,vs,e) {
  const S=vs.reduce((a,b)=>a+b,0n);
  const Z=-u-S, eta=mod(u+2n*S,p)===0n;
  const z=Array(Number(p)).fill(0n); z[0]=Z;
  if(eta){
    const W=-(u*u+2n*u*Z)/p-vs.reduce((a,b)=>a+b*b,0n);
    const w=Array(Number(p)).fill(1n);w[w.length-1]=1n-p;
    const F=t=>z.reduce((a,b,i)=>a+(b+t*w[i])**2n,0n)-W;
    let t=0n,q=1n;
    for(let i=0;i<2*e;i++,q*=p){
      let d=0n;while(d<p&&mod(F(t+q*d),p*q)!==0n)d++;
      assert(d<p);t+=q*d;
    }
    for(let j=0;j<z.length;j++)z[j]=mod(z[j]+t*w[j],q);
  }
  return [...z.map(b=>u+p*b),...vs.map(v=>p*v)];
}
let forced=0,probed=0;
for(const p of [3n,5n,7n,11n,13n])for(let u=1n;u<p;u++)for(let j=1n;j<=p+1n;j++)for(const vs of [[j],[j,1n],[j,1n,-2n]])for(let e=1;e<=3;e++){
  const eta=mod(u+2n*vs.reduce((a,b)=>a+b,0n),p)===0n;
  const w=(eta?3:2)*e+1, ys=produce(p,u,vs,e);
  for(let k=3;k<=13;k++){
    assert.equal(charge(p,k,e,ys),Math.max(0,k-1-w));
    forced++;
  }
  // Exhaust all first correction vectors for p=3,5 against the independent coefficient rule.
  if(p<=5n&&e===1){
    const z=[];let best=Infinity;
    function walk(){
      if(z.length===Number(p)){
        best=Math.min(best,charge(p,8,e,[...z.map(b=>u+p*b),...vs.map(v=>p*v)]));probed++;return;
      }
      for(let x=0n;x<p;x++){z.push(x);walk();z.pop();}
    }
    walk();assert(best>=Math.max(0,7-w));
  }
}
console.log({forced,probed});
