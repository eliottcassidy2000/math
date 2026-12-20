// Replay capped p-adic allocations used in the five-site gap proof.
const primes=[3,5,7,11,13,17,19,23,29,31,37,41,43,47];
let checks=0;
function val(n,p,r){n=Math.abs(n);let i=0;while(i<r&&n%p===0){n/=p;i++;}return i;}
for(let H=14;H<=28;H+=2) for(let T=Math.floor(H/3)+1;T<=1900;T++){
 const R=3*T-H,W=H-8*R-36;
 if((T&1)===0)continue;
 for(const p of primes)for(let r=1;r<=8;r++){
  const v=[val(R,p,r),val(T,p,r),val(W,p,r)].sort((a,b)=>b-a);
  if(p**v[1]>216||p**v[2]>216)throw Error('pairwise bound');
  if(p**(v[1]+v[2])>216**2)throw Error('combined loss');
  checks++;
 }
}
console.log(checks+' capped valuation triples verified');
