const Y=10n**18n,H=4095n;
const bound=1000000, sieve=new Uint8Array(bound+1).fill(1),pl=[];
for(let p=2;p<=bound;p++)if(sieve[p]){for(let j=p*p;j<=bound;j+=p)sieve[j]=0;pl.push([BigInt(p),BigInt(p)**12n]);}
const short=pl.filter(([p,q])=>p>2n&&q<=Y+1n);
function odd(n){while((n&1n)===0n)n>>=1n;return n;}
function rec(n,r,bank){
 for(const [p,q] of bank){
  if(q>n)break;if(n%q!==0n)continue;
  let x=q,e=12;while(n%(x*p)===0n){x*=p;e++}
  if(e%12===0||e%12===r)n/=x;
 }
 return n;
}
let bmax=1;
while(BigInt(bmax+1)**5n<=Y)bmax++;
const sf=new Uint8Array(bmax+1).fill(1);
for(let d=2;d*d<=bmax;d++)for(let j=d*d;j<=bmax;j+=d*d)sf[j]=0;
const gate=[[],[]], live=[[],[]];let tested=0;
for(let b=1;b<=bmax;b++)if(sf[b]){
 const B=BigInt(b)**5n;
 for(let a=1n;;a++){
  const W=B*a**3n;if(W>Y)break;if(W<=1n)continue;tested++;
  const h=odd(W-1n),j=odd(W+1n),U=W**4n-1n;
  for(let i=0;i<2;i++){
   const r=[1,5][i],d=rec(h,r,short);if(d>H)continue;
   if(d*rec(j,r,short)>H)continue;
   gate[i].push(String(W));
   const D=rec(U,r,pl);if(D<=H)live[i].push([String(W),String(D)]);
  }
 }
}
console.log({tested,gate,live});