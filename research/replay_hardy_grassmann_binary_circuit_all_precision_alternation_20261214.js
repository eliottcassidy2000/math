// Node.js; exact BigInt cross-check.
function f(q,m){q=BigInt(q); const pow=(a,n)=>a**BigInt(n);const G=j=>(pow(q,j)-1n)/(q-1n);const S=Array(m+1).fill(0n);let C=1n;S[0]=-pow(q,m-1)*G(m);
for(let h=1;h<=m;h++){C=C*BigInt(m-h+1)/BigInt(h);let s=Math.min(h,m-1), H=pow(q-1n,h-1),E=(H-((-1n)**BigInt(h-1)))/q, A=C*pow(q,m-1)*H,B=C*pow(q,m)*E; S[s-1]+=A*G(s);S[s]+=A*(G(m)-G(s)); S[h-1]-=B*G(h); S[h]-=B*(G(m)-G(h));}
const O=S.map((x,j)=>x/pow(q,j)).reverse();
return Array.from({length:m+3},(_,i)=>O.reduce((a,b,j)=>a+b*BigInt(Math.max(0,i+1-j)),0n));}
function C(m,k) {
  if(k<0||k>m)return 0n;
  let x=1n; for(let i=1;i<=k;i++)x=x*BigInt(m-i+1)/BigInt(i); return x;
}
function closed(m){
  const S=2n**BigInt(m-1); // q^(m-1), restored to avoid fractions
  const Q=Array(m+2).fill(0n);
  for(let k=0;k<=m;k++){
    let a=C(m,k)*(-2n)**BigInt(k)*(-1n)**BigInt(m);
    let b=C(m,k)*(-1n)**BigInt(m-k);
    Q[k]-=S*a; Q[k+1]+=a; Q[k]+=S*b; Q[k+1]-=2n*S*b;
  }
  Q[1]-=S-1n; Q[2]+=2n*(S-1n);
  return Array.from({length:m+3},(_,n)=>Q.reduce((a,b,j)=>a+b*BigInt(Math.max(0,n+1-j)),0n));
}
let tested=0;
for(let m=3;m<=300;m++){
  let a=f(2,m), b=closed(m);
  if(a.length!==b.length||a.some((x,i)=>x!==b[i]))throw Error('formula m='+m);
  if(a[0]!==0n)throw Error('mod 2');
  for(let n=1;n<m;n++){
    if(a[n]*((-1n)**BigInt(m+n+1))<=0n)throw Error('sign m='+m+',n='+n);
    tested++;
  }
  if(a.slice(m-1).some(x=>x!==a[m-1]))throw Error('plateau');
}
console.log(tested + ' alternating precision comparisons, m=3 through 300');
