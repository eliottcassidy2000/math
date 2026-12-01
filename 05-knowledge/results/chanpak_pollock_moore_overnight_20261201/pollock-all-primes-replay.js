
const plus=(A,B)=>Array.from({length:Math.max(A.length,B.length)},(_,i)=>(A[i]??0n)+(B[i]??0n));
const scale=(A,s)=>A.map(x=>x*s);
function trim(A){while(A.length>1&&!A.at(-1))A.pop();return A;}
const minus=(A,B)=>plus(A,scale(B,-1n));
function times(A,B){const C=Array(A.length+B.length-1).fill(0n); A.forEach((x,i)=>B.forEach((y,j)=>C[i+j]+=x*y));return C;}
const sum=A=>A.reduce(plus,[0n]);const sq=A=>times(A,A),cube=A=>times(A,sq(A));
function prem(A,B){B=trim(B);A=trim(A);while(A.length>=B.length && A.some(x=>x)){
 let q=Array(A.length-B.length).fill(0n).concat(scale(B,A.at(-1))); A=trim(minus(scale(A,B.at(-1)),q));
}return A;}
function resultant(A,B){
 let d=A.length-1,e=B.length-1,N=d+e;
 let M=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>i<e?(A[d-(j-i)]??0n):(B[e-(j-i+e)]??0n)));
 let sign=1n, div=1n;
 for(let k=0;k<N-1;k++){
  let i=k;while(i<N&&!M[i][k])i++;
  if(i===N)return 0n;
  if(i!==k){[M[i],M[k]]=[M[k],M[i]];sign=-sign;}
  let pivot=M[k][k];
  for(let i=k+1;i<N;i++)for(let j=k+1;j<N;j++){
   let x=M[i][j]*pivot-M[i][k]*M[k][j];if(x%div)throw Error('Bareiss');
   M[i][j]=x/div;
  }
  for(let i=k+1;i<N;i++)M[i][k]=0n;
  div=pivot;
 }
 return sign*M[N-1][N-1];
}
const u=[-2n,2n,1n,2n,0n], v=[-1n,0n,2n,3n,0n], w=[-3n,-2n,-1n,1n,0n], d=u.map((z,i)=>z-v[i]);
const L=v.map(z=>[-3n*z,1n]), K=trim(sum(L.map(cube))),D=trim(sum(L.map(sq)));
const B=L.map((_,i)=>minus(scale(D,d[i]),sum(L.map((a,j)=>scale(sq(a),d[j])))));
const C=L.map((_,i)=>minus(minus(scale(cube(D),w[i]),times(sq(D),sum(L.map((a,j)=>scale(sq(a),w[j]))))),sum(L.map((a,j)=>times(a,sq(B[j]))))));
const E=sum(L.map((a,i)=>plus(scale(times(a,times(B[i],C[i])),6n),times(D,cube(B[i])))));
const R=[-1265418n,1035588n,-138271n];
function eq(a,b){if(String(a)!==String(b))throw Error(String(a)+' != '+String(b));}
eq(K,[-918n,378n,-36n,5n]);eq(D,[126n,-24n,5n]);
eq(prem(E,K),scale(R,211410000n));
eq(resultant(K,D),94609620n);
eq(resultant(K,R),1185501131313332062500n);
console.log('Pseudoremainder and resultants verified.');

const P=70512816313n;function m(x){return (x%P+P)%P;}
function pow(a,n){let b=1n;for(a=m(a);n;n>>=1n,a=m(a*a))if(n&1n)b=m(b*a);return b;}
const ip=x=>pow(x,P-2n), dot=(a,b)=>m(a.reduce((s,z,i)=>s+z*b[i],0n));
for(let i=2n;i*i<=P;i++)if(P%i===0n)throw Error('not prime');
eq(94609620n,2n**2n*3n**8n*5n*7n*103n);
eq(211410000n,2n**4n*3n**6n*5n**4n*29n);
eq(1185501131313332062500n,2n**2n*3n**8n*5n**6n*41n*P);
function monic(a){a=trim(a.map(m));return a.at(-1)?scale(a,ip(a.at(-1))).map(m):a;}
function gcd(a,b){
 a=monic(a);b=monic(b);
 while(b.some(Boolean)){const c=monic(prem(a,b));a=b;b=c;}
 return a;
}
const alpha=21901312608n;
eq(gcd(K,R),[m(-alpha),1n]);
const l=v.map(x=>m(alpha-3n*x)), l2=l.map(x=>m(x*x)), D0=dot(l,l);
const beta=m(-dot(l2,d)*ip(D0)), bb=d.map(x=>m(x+beta));
const gamma0=m(-(dot(l2,w)+dot(l,bb.map(x=>m(x*x))))*ip(D0));
eq(beta,63489815368n);eq(gamma0,25610620140n);
function tail(h){
 const c=w.map((x,i)=>m(gamma0+x-h*l[i]*ip(3n)));
 const p2=m(c.reduce((s,x,i)=>s+3n*l[i]*x*x+3n*bb[i]*bb[i]*x-l[i],0n));
 const p1=m(c.reduce((s,x,i)=>s+3n*bb[i]*x*x-bb[i],0n));
 return [p2,p1];
}
eq(tail(0n)[0],34076652556n);eq(m(tail(1n)[0]-tail(0n)[0]),64693377617n);
eq(m(tail(0n)[0]+tail(2n)[0]-2n*tail(1n)[0]),0n);
eq(tail(29618317245n),[0n,17863413857n]);
console.log('Exceptional prime and its residual coefficients verified.');
function finiteBank(p){
 const cr=Array.from({length:p},(_,z)=>(z*z*z-z)%p),dr=Array.from({length:p},(_,z)=>(3*z*z+p-1)%p);
 for(let h=0;h<p;h++){
  const G=new Uint8Array(p);let have=0;
  for(let a=0;a<p&&have<p;a++){
   let c=((h-3*a*a-a)%p+p)%p, ix=[-2*a-c-3,2*a-2,a+2*c-1,2*a+3*c+1,0].map(z=>((z%p)+p)%p);
   for(let t=0;t<p&&have<p;t++){
    let x=(ix[0]+t)%p,y=(ix[1]+t)%p,z=(ix[2]+t)%p,q=(ix[3]+t)%p;
    let r=(cr[x]+cr[y]+cr[z]+cr[q]+cr[t])%p;
    if(!G[r]&&((dr[x]+dr[y]+dr[z]+dr[q]+dr[t])%p||(p===5&&((6*a-1)*dr[x]+2*dr[y]+(-12*a-1)*dr[z]+(-18*a-1)*dr[q])%p))){G[r]=1;have++;}
   }
  }
  if(have!==p)throw Error('missing residue '+[p,h,have]);
 }
}
let primes=0;
for(let p=5;p<500;p++){let i=2;while(i*i<=p&&p%i)i++;if(i*i<=p)continue;finiteBank(p);primes++;}
eq(primes,93);
console.log('93 small primes: every gap and lower residue has a regular control.');
