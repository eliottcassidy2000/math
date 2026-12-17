// Exact rational discrete analogue of positive truncation of a logarithmic inverse.
function gcd(a,b){return b===0n?(a<0n?-a:a):gcd(b,a%b);}
const q=(a,b=1n)=>{const d=gcd(a,b);return [a/d,b/d];};
const add=([a,b],[c,d])=>q(a*d+c*b,b*d);
const mul=([a,b],[c,d])=>q(a*c,b*d);
const neg=([a,b])=>[-a,b];
const Z=q(0n), I=q(1n), N=30;
let tests=0;
for(let base=2n;base<=9n;base++){
  const nu=[Z,...Array.from({length:N},(_,i)=>q(1n,2n*BigInt(i+1)*base**BigInt(i+1)))];
  const K=[I];
  for(let i=1;i<=N;i++)K[i]=nu.slice(1,i+1).reduce((x,b,k)=>add(x,mul(b,K[i-k-1])),Z);
  for(let H=1;H<=12;H++){
    const J=K.slice(0,H+1), T=K.map((x,j)=>j>H?x:Z);
    for(let n=0;n<=N;n++){
      const R=nu.slice(1,n+1).reduce((x,b,k)=>add(x,neg(mul(b,T[n-k-1]))),T[n]);
      const S=n<=H?Z:nu.slice(1,n+1).reduce((x,b,k)=>add(x,mul(b,J[n-k-1]??Z)),Z);
      if(R[0]<0n||R[0]*S[1]!==S[0]*R[1])throw Error("truncation certificate");
      tests++;
    }
  }
}
console.log(tests+" exact discrete positivity and gluing checks");
