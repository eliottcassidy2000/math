'use strict';
const ck=(b,msg)=>{if(!b)throw Error(msg)};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const rng=n=>Array.from({length:n},(_,i)=>i);
function det(M){
 let den=1n,sgn=1n;const A=M.map(r=>r.slice());
 for(let k=0;k<A.length-1;k++){
  if(!A[k][k]){
   const j=A.findIndex((r,i)=>i>k&&r[k]!==0n);
   if(j<0)return 0n;
   [A[k],A[j]]=[A[j],A[k]];sgn=-sgn;
  }
  let p=A[k][k];
  for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++){
   const t=p*A[i][j]-A[i][k]*A[k][j];
   ck(t%den===0n,'Bareiss exact');
   A[i][j]=t/den;
  }
  for(let i=k+1;i<A.length;i++)A[i][k]=0n;
  den=p;
 }
 return sgn*A.at(-1).at(-1);
}
function test(q,W,U,enumerate){
 const G=rng(q).filter(a=>gcd(a,q)===1), g=G.length,N=2*g;
 const rows=[0,1].flatMap(s=>G.map(a=>[s,a]));
 const index=(a,b)=>G.findIndex(c=>c*a%q===b);
 // Clear denominator g in the ideal sheet.
 const B=rows.map(([s,a])=>rows.map(([t,b])=>s===t?BigInt(g)*W[index(a,b)]:U));
 const L=B[0].reduce((a,b)=>a+b,0n),L2=L*L,D=L2**BigInt(N-1);
 ck(B.every((r,i)=>r.reduce((a,b)=>a+b,0n)===L&&B.reduce((a,z)=>a+z[i],0n)===L),'stochastic');
 const Q=B.map((r,i)=>B.map((s,j)=>B.reduce((a,row)=>a+row[i]*row[j],0n)));
 const M=Q.slice(1).map((r,i)=>r.slice(1).map((x,j)=>(i===j?L2:0n)-x));
 const T=det(M), defect=D-BigInt(N)*T;
 ck(defect>=0n,'tree cap');
 const tr=Q.reduce((s,r,i)=>s+r[i],0n)-L2;
 const mass=W.reduce((a,b)=>a+b,0n), pair=W.reduce((a,w)=>a+w*w,0n);
 ck(tr===BigInt(g*g)*((mass-U)**2n+2n*(BigInt(g)*pair-mass*mass)),'collision identity');
 ck(defect*L2<=D*tr,'upper bound');
 ck(2n*defect*L2*L2>=D*(2n*tr*L2-tr*tr),'second order lower bound');
 if(enumerate){
  let sum=0n;const par=[0];const rec=i=>{
   if(i===N){
    for(let a=1;a<N;a++){
     let k=a,t=0;while(k&&t++<N)k=par[k];
     if(k)return;
    }
    sum+=rng(N-1).reduce((s,j)=>s*Q[j+1][par[j+1]],1n);
   }else for(let j=0;j<N;j++)if(j!==i){par[i]=j;rec(i+1);}
  };
  rec(1);ck(sum===T,'physical parent-choice tree sum');
 }
 return Number(defect)/Number(D);
}
ck(test(5,[10n,10n,10n,10n],40n,false)===0,'perfect baseline');
const hostile=test(5,[40n,0n,0n,0n],40n,false);
ck(hostile===1-(3/4)**6,'hostile with exact total');
for(let x=1;x<=40;x++)test(3,[BigInt(x*x%53),BigInt(x*7%19)],BigInt(x),true);
function numeric(q,X){
 const G=rng(q).filter(a=>gcd(a,q)===1),W=G.map(()=>0n);
 const prime=new Uint8Array(X+1).fill(1); prime[0]=prime[1]=0;
 for(let p=2;p<=X;p++)if(prime[p]){
  for(let n=p*p;n<=X;n+=p)prime[n]=0;
  const i=G.indexOf(p%q);if(i!==-1)W[i]+=BigInt(Math.round(1e6*Math.log(p)*(1-p/X)));
 }
 return test(q,W,BigInt(X)*500000n,false);
}
console.log('40 independent parent censuses; hostile deficit',hostile);
for(const X of [1000,10000,100000])console.log('q=8, X='+X,'tree deficit (rounded weights)',numeric(8,X));
