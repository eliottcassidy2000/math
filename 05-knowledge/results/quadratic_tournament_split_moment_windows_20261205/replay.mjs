
function test(n,m,full){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 let seen=new Map;
 const dim=1<<n;
 for(let mask=0;mask<1<<E.length;mask++){
  const A=Array.from({length:n},()=>new Uint8Array(n));
  for(let k=0;k<E.length;k++){const [i,j]=E[k];A[i][j]=(mask>>k)&1;A[j][i]=1-A[i][j];}
  const K=new Int8Array(n*n);const C=new Int8Array(n*n);
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let k=0;k<n;k++)C[n*i+j]+=A[i][k]*A[k][j];
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)K[n*i+j]=((full?C[n*i+j]:C[n*i+j]-C[n*j+i])+m)%m;
  const dp=new Int32Array(n*dim);for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
  for(let s=1;s<dim-1;s++)for(let i=0;i<n;i++)if(dp[s*n+i])for(let j=0;j<n;j++)if(!(s>>j&1)&&A[i][j])dp[(s|1<<j)*n+j]+=dp[s*n+i];
  const h=[...dp.slice(-n)].reduce((a,b)=>a+b),key=K.join();
  const t=seen.get(key);if(t&&t[1]!==h)return [n,m,full,t,[mask,h],key];
  if(!t)seen.set(key,[mask,h]);
 }
 return [n,m,full,seen.size];
}

function data(mask,n){
 const E=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const A=Array.from({length:n},()=>Array(n).fill(0));
 for(const [k,[i,j]] of E.entries()){A[i][j]=(mask>>k)&1;A[j][i]=1-A[i][j];}
 return A;
}
function square(A,m){return A.map((r,i)=>A.map((c,j)=>r.reduce((z,a,k)=>z+a*A[k][j],0)%m));}
function par(A){return A.map(r=>r.reduce((a,b)=>a+b,0)%2);}
function insist(x){if(!x)throw Error('failed');}
const check=[];
for(const n of [2,3,4,5,6]){
 let t=test(n,2,true);check.push(t);
 if(n<6)insist(t.length===4);else insist(t.length===6);
}
const B=[data(7666,6),data(8204,6)];
insist(JSON.stringify(square(B[0],2))===JSON.stringify(square(B[1],2)));
insist(par(B[0]).join()===par(B[1]).join());
const paths=A=>{
 const n=A.length,w=1<<n,a=new Int32Array(n*w);
 for(let i=0;i<n;i++)a[(1<<i)*n+i]=1;
 for(let s=1;s<w;s++)for(let i=0;i<n;i++)if(s>>i&1&&a[s*n+i])for(let j=0;j<n;j++)if(!(s>>j&1)&&A[i][j])a[(s|1<<j)*n+j]+=a[s*n+i];
 return a.slice((w-1)*n).reduce((x,y)=>x+y);
};
insist(B.map(paths).join()==='13,25');
const spectral=[test(5,3,false),test(6,3,false),test(6,5,false)];
insist(spectral.every(t=>t.length===4));
console.log({leastBinarySquareHamiltonCollision:6,sameDegreeParityExample:B.map(par),hamiltonCounts:B.map(paths),checks:check,oddSkewChecks:spectral});
