const assert=require('node:assert/strict');
for(let k=2;k<=4;k++)for(let t=2;t<=4;t++)for(let j=1;j<=t;j++){
 const n=1+k*t,N=1<<n;let w=0,W=0,degree=0,worst=0,A=new Uint8Array(N);
 for(let x=0;x<N;x++){
  let f=x&1,ans=0,mask=1;
  for(let b=0;b<j;b++){
   const p=1+b*k,Q=(1<<k)-1,X=x>>>p&Q;f^=X===0?1:0;
   if((X&((1<<(k-1))-1))===0){ans^=1;mask|=1<<(p+k-1);}
  }
  let R=ans;for(let i=0;i<n;i++)if((mask>>>i)&1)R^=(x>>>i)&1;
  assert.equal(R,f);A[x]=f;w+=f;
  let s=x&1;for(let b=0;b<j;b++)s^=(x>>>(1+b*k))&1;
  W+=s?-f:f;worst=Math.max(worst,j*(k-1)+1);
 }
 assert.equal(w,N/2);assert.equal(Math.abs(W),2**(j+(t-j)*k));
 for(let b=1;b<N;b*=2)for(let x=0;x<N;x++)if(x&b)A[x]^=A[x^b];
 for(let x=0;x<N;x++)if(A[x])degree=Math.max(degree,x.toString(2).replace(/0/g,'').length);
 assert.equal(degree,k);
 console.log({k,t,j,n,degree,depth:worst,walsh:W});
}
