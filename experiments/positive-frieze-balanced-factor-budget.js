const assert=require('node:assert/strict');
const cases=[[1,1],[1,3],[2,2,5,7],[1,1,1,7],[3,5,7,9],[0,4,4,8],[0,0,1,2,3,4],[0,0,1,1,1,9],[2,3,5,7,11,13,17,19]];
let checked=0;
for(const a of cases){
 const S=a.reduce((x,y)=>x+y,0);if(S%2)continue;
 const n=a.length,X=1n<<24n,P=X**4n,H=X**3n,D=16n*X**2n;
 const ps=a.map((x,i)=>P+H*BigInt(x)+H*BigInt(i+1)/BigInt(100*n*n));
 const N=ps.reduce((x,y)=>x*y,1n);
 for(let m=1;m<(1<<n)-1;m++){
  let P1=1n,k=0,s=0;
  for(let i=0;i<n;i++)if(m>>i&1){P1*=ps[i];k++;s+=a[i];}
  const sum=P1+N/P1;
  assert.equal(sum*sum*D*D<=4n*N*(D+1n)**2n,k===n/2&&s===S/2,[a,m]);
  checked++;
 }
}
console.log({checked});
