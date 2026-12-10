// Replay: node mixed_radix_ray_board_20261210.js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function coordinates(R){
  const N=R.reduce((a,b)=>a*b,1), P=R.map((_,i)=>R.slice(0,i).reduce((a,b)=>a*b,1));
  const digits=Array.from({length:N},(_,z)=>R.map((r,i)=>Math.floor(z/P[i])%r));
  const block=(x,y)=>R.reduce((s,r,i)=>s+P[i]*((digits[x][i]+digits[y][i])%r),0);
  return {N,block};
}
function factor(n){
  const P=[];
  for(let p=2;p<=n;p++)if(n%p===0){let q=1;while(n%p===0){n/=p;q*=p;}P.push([p,q]);}
  return P;
}
function kernel(R,M,b){
  const {N,block}=coordinates(R), cols=N*N;
  let size=1n;
  for(const [p,P] of factor(M)){
    let q=P;
    let A=Array.from({length:4*N},()=>new Int32Array(cols));
    for(let x=0;x<N;x++)for(let y=0;y<N;y++){
      const j=x*N+y;
      for(let row of [x,N+y,2*N+block(x,y)])A[row][j]=1;
      A[3*N+(x+y)%N][j]=b%q;
    }
    let r=0;
    while(q>1){
      for(let j=0;j<cols;j++){
        let i=r;while(i<A.length&&A[i][j]%p===0)i++;
        if(i===A.length)continue;
        [A[r],A[i]]=[A[i],A[r]];
        let inv=1;while(inv*A[r][j]%q!==1)inv++;
        for(let k=0;k<cols;k++)A[r][k]=inv*A[r][k]%q;
        for(i=r+1;i<A.length;i++){
          const c=A[i][j];if(c)for(let k=0;k<cols;k++)A[i][k]=(A[i][k]+q*q-c*A[r][k])%q;
        }
        r++;
      }
      size*=BigInt(p)**BigInt(cols-r);
      for(let i=r;i<A.length;i++)for(let j=0;j<cols;j++){
        if(A[i][j]%p)throw Error('nonintegral residual');
        A[i][j]/=p;
      }
      q/=p;
    }
  }
  return size;
}
let checked=0;
for(const R of [[2,2],[2,2,2],[2,4],[4,2],[3,3],[2,3],[3,2],[4,3],[3,4],[2,2,2,2],[4,4],[3,3,3]]){
  const {N}=coordinates(R), beta=R.reduce((s,r)=>s+r-1,0);
  const F=N*N-4*N+4+beta, D=N-1-beta;
  for(let M=1;M<=N;M++)if(N%M===0)for(let b=1;b<=M;b++)if(M%b===0){
    const expected=BigInt(M)**BigInt(F)*BigInt(b)**BigInt(D-1)*BigInt(gcd(b,R[0]))*
      R.slice(1).reduce((v,r)=>v*BigInt(gcd(M,r)),1n);
    const got=kernel(R,M,b);
    if(got!==expected)throw Error(JSON.stringify({R,M,b,got:got.toString(),expected:expected.toString()}));
    checked++;
  }
}
console.log(JSON.stringify({checked}));
