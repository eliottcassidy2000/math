// Fixed interval Kummer index: replay the clique law over arbitrary cyclic clocks,
 // then compare the power masks with independently computed multiplicative orders.
 // Run with Node; optional cutoff (default 2,000,000).
const mod=(x,q)=>(x%q+q)%q;
function gate(q,a,k) {
  if(a===0){let options=q-1;for(let j=1;j<=k;j++)if(options--<=0)return false;return true;}
  const S=[0];
  function go(j) {
    if(j>k)return true;
    for(let z=0;z<q;z++)if(S.every((y,i)=>mod(z-y+(1-(j-i))*a,q)!==0)){
      S.push(z);const ok=go(j+1);S.pop();if(ok)return true;
    }
    return false;
  }
  return go(1);
}
let local=0;
for(const q of [2,3,4,5,7,9,25])for(let a=0;a<q;a++)for(const k of [q-1,q,q+1]){
  if(gate(q,a,k)!==(a!==0||k<q))throw Error("gain stencil");
  local++;
}
function pow(a,b,p){let r=1;while(b){if(b%2)r=r*a%p;a=a*a%p;b=Math.floor(b/2);}return r;}
const N=Number(process.argv[2]||2000000),s=new Uint8Array(N+1),hist=Array(8).fill(0),first=Array(8).fill(0),all=Array(8).fill(0);let good=0,active=0;
for(let p=2;p<=N;p++)if(!s[p]){
  for(let j=p*p;j<=N;j+=p)s[j]=1;
  if(p%8!==5||p<=7)continue;
  let mask=0,order=p-1;
  for(let r=2,n=p-1;r<=n;r++)if(n%r===0){
    while(n%r===0)n/=r;
    while(order%r===0&&pow(2,order/r,p)===1)order/=r;
  }
  [3,5,7].forEach((q,i)=>{
    const split=(p-1)%q===0&&pow(2,(p-1)/q,p)===1;
    if(split!==((p-1)/order%q===0))throw Error("index");
    if(split)mask|=1<<i;
  });
  good++;hist[mask]++;if(!first[mask])first[mask]=p;
  for(const d of [9,25,27,49,125]){
    const split=(p-1)%d===0&&pow(2,(p-1)/d,p)===1;
    if(split!==((p-1)/order%d===0))throw Error("prime-power index");
  }
  if((p-1)%105===0){active++;all[mask]++;}
}
console.log({local,good,hist,first,active,all});
/*
Prime-power supplement.
For any odd d≤k with d|p−1, replace “not an ℓ-th power” by “not a
d-th power” and run the same clique on Z/d. Its obstruction is exactly
d | index_p(2). If d>k it always survives. This is a more discriminating
predicate, not the ordinary primitive-root predicate.

The degree argument in the proof works for all odd D, not only squarefree D.
Consequently conditional on p≡5 mod 8,
  Pr(v_ℓ(index_p(2)) ≥ b) = 1/[ℓ^(2b−1)(ℓ−1)] for b≥1,
and the valuations at any fixed set of odd primes are independent in the
limit. Indeed test simultaneous lower bounds by D=product ℓ^b, and use
the factorization of D φ(D). No uniform growing-cutoff assertion follows.

Run with default cutoff: odd-gate masks for 3,5,7 occur 28788, 5763,
1502, 305, 753, 144, 39, 5 times. First occurrence of mask 7: 924421.
*/
