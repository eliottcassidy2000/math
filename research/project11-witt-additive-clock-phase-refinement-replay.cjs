const assert=require('node:assert/strict');
const mod=(x,m)=>(x%m+m)%m;
function pow(x,k,m){let z=1;while(k){if(k&1)z=z*x%m;k>>=1;x=x*x%m;}return z;}
function teich(x,p,m){let k=p**m;for(let i=0;i<m;i++)x=pow(x,p,k);return x;}
function phases(p,g,m,step=1){
 const Q=p**m,T=step*(p-1),P=Q*T;
 const z=Array.from({length:Q},(_,i)=>mod(-i,Q));
 for(let i=0;i<Q;i++)assert.equal(mod(z[mod(i-1,Q)]-z[i],Q),1);
 return Array.from({length:p-1},(_,t)=>{
  const n=Array.from({length:P},(_,i)=>i).find(i=>i%step===0&&pow(g,i,p)===1+t&&i%Q===mod(teich(1+t,p,m)-1,Q));
  assert.notEqual(n,undefined);
  for(let i=0;i<Q;i++)assert.equal(mod(z[mod(i-n,Q)]-z[i],Q),n%Q);
  return n;
 });
}
for(const [p,g,step] of [[5,2,3],[7,3,1]])for(let m=1;m<=4;m++){
 const x=phases(p,g,m,step);
 if(m>1)assert.equal(x.map(i=>i%(step*(p-1)*p**(m-1))).join(','),phases(p,g,m-1,step).join(','));
 if(p===5&&m===2)assert.equal(x.join(','),'0,81,267,198');
 console.log({p,m,phases:x});
}

for(let m=1;m<=4;m++){
 const p=5,Q=p**m,T=12, unit=mod(teich(2,p,m)-1,Q);
 const k=Array.from({length:Q},(_,i)=>i).find(i=>i*unit%Q===21%Q);
 const y=Array.from({length:4},(_,t)=>Array.from({length:T*Q},(_,i)=>i).find(i=>i%3===0&&pow(2,i,5)===1+t&&i%Q===mod(k*(teich(1+t,p,m)-1),Q)));
 assert.equal(y[1],21%(T*Q));
 if(m===2)assert.equal(y.join(','),'0,21,147,18');
 console.log({m,calibrated:y});
}