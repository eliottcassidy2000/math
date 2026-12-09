"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)};
function pow(a,n,m){let r=1n;while(n){if(n&1n)r=r*a%m;a=a*a%m;n>>=1n}return r}
let words=0;
for(let k=1;k<=10;k++)for(let a=0;a<2**k;a++){
 const w=a.toString(2).padStart(k,'0'),D=1n<<BigInt(k);
 let P=1n,C=0n,d=1n;for(const b of w){if(b==='1'){P*=3n;C=3n*C+d}d*=2n}
 for(const y of [1n,2n,91n]){
  let j=0n;if(P>1n){let x=D*y%P;while(x!==C%P){x=x*2n%P;j++;assert(j<2n*P/3n,'unit order')}}
  const per=P>1n?2n*P/3n:1n;
  while((D*y<<j)<=C)j+=per;
  const N=((D*y<<j)-C)/P;
  let x=N;for(const b of w){assert(x%2n===BigInt(b),'physical word');x=b==='1'?(3n*x+1n)/2n:x/2n}
  assert(x===(y<<j),'target');words++;
 }
}
const d=57,N=d*d+1;const bounds=[6,7].map(q=>Math.ceil(N*(65-8*q)/(2*q)));
assert(bounds[0]===4605&&bounds[1]===2090,'geometric budget');
console.log(JSON.stringify({words,bounds,vertices:N,edges:N*d/2}));