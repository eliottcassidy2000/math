// Replays the threshold-12 short-factor gate, using BigInt throughout.
const Y=10n**60n;
function run(r){
 const vals=new Set(), k=12n,v=k+BigInt(r);
 let maxb=1;while(BigInt(maxb+2)**v<=Y+1n)maxb+=2;
 const sf=new Uint8Array(maxb+1).fill(1);
 for(let p=3;p*p<=maxb;p+=2)for(let j=p*p;j<=maxb;j+=p*p)sf[j]=0;
 for(let b=1;b<=maxb;b+=2)if(sf[b]){
  const c=BigInt(b)**v;
  for(let a=1n;;a+=2n){const n=c*a**k;if(n>Y+1n)break;vals.add(n)}
 }
 const odd=x=>{while((x&1n)===0n)x>>=1n;return x};
 let checks=0;
 const passed=new Set();
 function check(w){
  if(w<2n||w>Y)return;
  checks++;
  if(vals.has(odd(w-1n))&&vals.has(odd(w+1n)))passed.add(w);
 }
 for(const n of vals){check(n+1n);check(2n*n+1n);check(2n*n-1n)}
 if(passed.size!==1||!passed.has(3n))throw Error("unexpected root");
 return {r,maxb,oddParts:vals.size,checks,passed:[...passed].map(String)};
}
for (const r of [1,5]) console.log(run(r));
