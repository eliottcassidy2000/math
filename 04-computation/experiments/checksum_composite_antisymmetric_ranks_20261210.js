// Exact admissibility, marginal and cyclotomic-rank control for composite masks.
function trim(x){while(x.length&&x.at(-1)===0n)x.pop();return x;}
function divRem(x,y){
  x=x.map(BigInt);const q=Array(Math.max(0,x.length-y.length+1)).fill(0n);
  for(let i=x.length-1;i>=y.length-1;i--){
    const k=i-y.length+1;
    q[k]=x[i];
    for(let j=0;j<y.length;j++)x[k+j]-=q[k]*y[j];
  }
  return [trim(q),trim(x)];
}
const cp=[null];
function phiPoly(n){
  if(cp[n])return cp[n];
  let a=Array(n+1).fill(0n);a[0]=-1n;a[n]=1n;
  for(let d=1;d<n;d++)if(n%d===0){
    const [b,r]=divRem(a,phiPoly(d));if(r.length)throw Error("cyclotomic division");a=b;
  }
  return cp[n]=a;
}
function ranks(mask){
  const n=mask.length;
  for(let i=1;i<n;i++)if(mask[i]*mask[n-i])throw Error("not antisymmetric");
  if(!mask[0])throw Error("missing anchor");
  let orders=[],rank=n;
  for(let d=1;d<=n;d++)if(n%d===0&&!divRem(mask,phiPoly(d))[1].length){
    orders.push(d);rank-=phiPoly(d).length-1;
  }
  return {n,rank,orders};
}
function matrixMask(A){
  const p=A.length,q=A[0].length;
  return Array.from({length:p*q},(_,i)=>A[i%p][i%q]);
}
function two(q){
  let A=Array.from({length:2},()=>Array(q).fill(0)); A[0][0]=1;
  for(let i=1;i<q/2;i++){A[0][i]=1;A[1][q-i]=1;}
  return A;
}
function three(q){
  let A=q%6===5?[[1,0,3,0,1],[2,0,0,3,0],[0,3,0,0,2]]:
    [[1,0,0,3,0,0,3],[2,2,0,0,3,0,0],[0,1,3,0,0,3,0]];
  for(let s=A[0].length;s<q;s+=6){
    const R=Array.from({length:3},()=>Array(s+6).fill(0));
    for(let i=0;i<3;i++)for(let j=0;j<s;j++)R[i][j<=s/2?j:j+6]=A[i][j];
    for(let h=1;h<=3;h++){
      const j=(s-1)/2+h, z=s+6-j;
      if(h<3){R[0][j]=3;R[1][z]=3;}else R[2][j]=R[2][z]=3;
    }
    A=R;
  }
  if(A.some(row=>row.reduce((a,b)=>a+b,0)!==q)||
     A[0].some((_,j)=>A.reduce((s,row)=>s+row[j],0)!==3))throw Error("marginals");
  return A;
}
function threePrimes(q){
  const n=6*q, P=Array(n).fill(0), g=n/2+n/3;
  for(const i of [1,2])P[(n/2+i*n/3-g+n)%n]=1;
  for(let j=1;j<q;j++)P[(j*6-g+n)%n]=1;
  return P;
}
const out=[];
for(let q of [3,5,7,11,13,17,19,23,29]){
  const a=ranks(matrixMask(two(q)));
  if(a.rank!==q+1)throw Error("two");
  if(q===3){out.push(a);continue;}
  const b=ranks(matrixMask(three(q))),c=ranks(threePrimes(q));
  if(b.rank!==2*q-1||c.rank!==4*q+2||c.orders.join()!==String(6*q))throw Error("odd");
  out.push(a,b,c);
}
console.log(JSON.stringify(out));
