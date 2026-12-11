const assert=require('node:assert/strict');
const gcd=(a,b)=>b===0?a:gcd(b,a%b);
const R=(a,c,n)=>{let r=0;for(let u=1;u*a+c<=n;u++)r+=Number((n-u*a)%c===0);return r;};
let checks=0;
for(let Q=4;Q<=512;Q*=2){
  const tau=Array(Q).fill(0);
  for(let a=1;a<Q;a+=2)for(let k=a;k<Q;k+=a)tau[k]++;
  let N=0,C=0;
  for(let a=1;a<Q;a+=2)for(let c=1;c<Q;c+=2){
    const rep=R(a,c,Q);
    let empty=gcd(a,c)===1;
    let inverse=1;while(a*inverse%Q!==1)inverse+=2;
    if(empty&&c>Q-a)empty=false;
    if(empty)for(let i=1;i<a;i++){
      const j=(c*i*inverse)%Q;
      if(j<=c){empty=false;break;}
    }
    assert.equal(empty,rep>0);
    N+=Number(empty);C+=R(a,c,Q-a*c);checks++;
  }
  assert.equal(N,tau.reduce((s,x,k)=>s+x*(tau[Q-k]??0),0)-C);
}
console.log(checks+' lattice/additive checks and eight convolution identities.');