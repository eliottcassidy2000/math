// node research/gauss-gilbreath-reflected-sparse-trace-replay.js
let n=0,vals=[];
for(let m=2;m<=5;m++){
 const K=1<<m,H=K/2,f=Array(13).fill(Infinity);
 for(let mask=1;mask<1<<H;mask++){
  if(mask&1)continue;
  n++;let a=Array(K).fill(0),inw=0;
  for(let i=0;i<H;i++)if(mask>>i&1){a[i]=1;a[K-1-i]=1;inw++}
  for(let b=1;b<K;b*=2)for(let j=0;j<K;j++)if(j&b)a[j]^=a[j^b];
  const t=a.reduce((s,x)=>s+x,0);if(t<f.length)f[t]=Math.min(f[t],inw);
 }
 vals.push([K,f]);
}
if(n!==32902 || JSON.stringify([2,4,6,8,10].map(i=>vals[3][1][i]))!=="[8,4,2,2,1]")throw Error("certificate");
console.log(JSON.stringify({n,vals}));
