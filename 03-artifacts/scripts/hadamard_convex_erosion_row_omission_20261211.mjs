import assert from 'node:assert/strict';
const gcd=(a,b)=>b?gcd(b,a%b):a, sq=x=>Math.floor(Math.sqrt(Math.floor(x)));
const even=n=>n%2===0?1:-1;
function literal(P,Q,T,k){
 let N=0,d=0,lx=-1,ly=-1;
 for(let y=-sq(T/P);y<=sq(T/P);y++){
  const j=Math.abs(y),b=Math.min(sq((T-P*j*j)/Q)-k,sq((T-P*(j+k)**2)/Q));
  if(b<0||isNaN(b))continue;
  N+=2*b+1;d+=even(b+y);
  if(y===0)lx=b;ly=Math.max(ly,j);
 }
 return {N,d,lx,ly};
}
function seam(P,Q,T,k){
 const L=P+Q,C=Math.ceil(k*(P-Q)/2);
 let count=0,sign=0,inv=0;
 while(inv*P%L!==1)inv++;
 function segment(n){if(n>0){count+=n;sign-=n&1;}}
 for(let x=1;x<=k;x++){const n=Math.min(sq((T-Q*x*x)/P),Math.floor((Q*x-C-Q*k)/P));if(n>0){count+=n;sign-=even(x)*(n&1);}}
 for(let y=1;y<=k;y++){const n=Math.min(sq((T-P*y*y)/Q),Math.floor((P*y+C-P*k-1)/Q));if(n>0){count+=n;sign-=even(y)*(n&1);}}
 for(let z=C-P*k;z<C+Q*k;z++){
  const lo=Math.max(-z/P,z/Q),hi=sq((L*T-z*z)/(P*Q));
  const r=((-inv*z)%L+L)%L;
  const a=Math.floor((lo-r)/L)+1,b=Math.floor((hi-r)/L),n=Math.max(0,b-a+1);
  count+=n;sign+=L%2?(n&1)*even(r+a*L):n*even(z);
 }
 return [count,sign];
}
let tests=0,ordinary=0;
for(let P=1;P<=10;P++)for(let Q=1;Q<=10;Q++)if(gcd(P,Q)===1)for(let T=3;T<=1500;T+=7){
 const A=literal(P,Q,T,0),m=sq(T/Math.max(P,Q));
 for(let k=0;k<=m;k++){
  const B=literal(P,Q,T,k),[n,s]=seam(P,Q,T,k);
  const h=j=>Math.sqrt((T-P*j*j)/Q),L=A.ly,J=B.ly;
  let r=0;while(r<=J&&h(r)-h(r+k)<k-1e-10)r++;
  const F=new Set(Array.from({length:J+1},(_,j)=>j+(j<r?0:k)));
  const g=[...Array(L+1)].reduce((p,_,i)=>p+(F.has(i)?0:even(i+sq((T-P*i*i)/Q))),0);
  const a=i=>even(i+sq((T-P*i*i)/Q));
  assert.equal(B.d,even(k)*(A.d-2*g+a(0)-a(r===0?k:0)));
  if(k&&J===L-k&&r>0){
   const sum=Array.from({length:k},(_,i)=>a(r+i)).reduce((x,y)=>x+y,0);
   assert.equal(B.d,even(k)*(A.d-2*sum));
   const U=Array.from({length:k},(_,i)=>2*sq((T-P*(r+i)**2)/Q)+1).reduce((x,y)=>x+y,0);
   assert.equal(A.N-B.N,2*U+2*k*(2*r-1));ordinary++;
  }
  const axis=(x,y)=>1+even(x)+even(y)-2;
  assert.equal(A.N-B.N,4*n+2*(A.lx+A.ly-B.lx-B.ly));
  assert.equal(B.d,even(k)*(A.d-axis(A.lx,A.ly)-4*s)+axis(B.lx,B.ly));
  tests++;
 }
}
console.log({tests,ordinary});
for(const [P,Q] of [[1,1],[1,4],[3,5],[5,8]])for(const T of [100,1000,1000000]){
 const A=literal(P,Q,T,0),B=literal(P,Q,T,1);
 console.log({P,Q,T,deltaBefore:A.d,deltaAfter:B.d,correction:A.d+B.d});
}