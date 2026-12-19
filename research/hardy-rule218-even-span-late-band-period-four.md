# Rule 218: exact even-span near-maximal delay counts

The [sharp width theorem](https://github.com/eliottcassidy2000/math/blob/15d50d2cd3a2bef996cd266eb0c2313969da52d4/research/hardy-rule218-sharp-finite-span-delay-all-widths.md) gives worst first triple H at each exact span. The odd near-maximal band now has a period-eight count. The even band has an exact convolution, with period **four** and a different one-row gap.

Let the exact even span be n, write its diameter D=n−1=2m+1 and p=m mod 2, so H=m+1+p. For any deficit s>=0 under the explicit condition **D>4s+4−4p**, the number of normalized seeds whose first Rule 90 triple is at H−s equals

    (N_r − S_r((p+r+1) mod 2)) at r=s−p
    + S_r((p+r+1) mod 2) at r=s+1−p,

where terms at negative r vanish and

    N_r = sum from j=0 to r of E(j) E(r−j)
    S_r(b) = sum from j=0 to r of F(j,b) F(r−j,b)
    E(0)=1, E(j)=2^(j−1) for j>=1
    F(0,b)=[b=0]; F(1,b)=[b=1]; F(j,b)=2^(j−2) for j>=2.

In particular the near-top counts start **1,3,8,13,43,72** for n≡2 mod 4, and **1,0,4,5,19,31** for n≡0 mod 4, when each deficit is inside its valid band. In the latter class there is no seed exactly one row below the maximum. Rule 218 reacts on the next row, so the same deficit applies to the split.

## Why interleaving disappears

By the uniform closest-pair bound, a seed surviving until H−s has minimum opposite gap at least 2(H−s)−3 = D−2+2p−2s. By the stated condition this exceeds half the diameter. An interleaving would contain three alternating occupied parities along the line, with both successive gaps greater than half the diameter, a contradiction. Consequently every such seed has ordered rails, with all even sites to the left and all odd sites to the right (the normalized endpoints fix this order).

Write left and right occupied widths as 2j and 2(r−j), so the facing gap is 2(m−r)+1. A rail of width 2j has E(j) endpoint-fixed patterns, partitioned by the nearest outward bit into the two F(j,b) classes. The [ordered-rail clock](https://github.com/eliottcassidy2000/abstract-structures/blob/c3d564b6a8a69d61cc7b030ae2ceddb6166a4877/abstract-concepts/rule218-separated-parity-rails-sharp-clock.md) gives first triple m−r+1+epsilon, with epsilon=1 iff both nearest outward bits equal b=(m−r+1) mod 2. This gives the two convolution terms. Conversely seeds counted in those terms have the claimed exact first-triple row. Increasing n by four fixes p, and the bijection is obtained by moving the entire right rail four sites farther right; it keeps the two shapes, weight and the reflection-fixed condition.

There is also a weight and reflection refinement. In the convolutions replace E(0) by z, E(j) by z²(1+z)^(j−1), and for j>=2 replace F(j,b) by z^(2+b)(1+z)^(j−2). The j=0 and j=1 F terms use z and z², respectively, on their nonzero cases. Coefficients count total seed population. For reflection-fixed seeds, r must be even and the two rails mirror each other. At r=2j use only one copy of the count E(j) or F(j,b), instead of the product or convolution; the weight is twice that of the single rail. This is a finite-seed distinction, not a Rule 30 prize result.

## Replay against direct rows

~~~js

const E=j=>j===0?1n:1n<<BigInt(j-1);
const F=(j,b)=>j<2?BigInt(j===b):1n<<BigInt(j-2);
function count(p,s){
 const c=(r,sh)=>{
  let out=0n;if(r<0)return out;
  const b=(p+r+1)&1;
  for(let i=0;i<=r;i++){
   const z=F(i,b)*F(r-i,b);
   out+=sh?z:E(i)*E(r-i)-z;
  }
  return out;
 };
 return c(s-p,0)+c(s+1-p,1);
}


function run(n){
 let best=0,wins=[],hist=Array(n+10).fill(0),count=0;
 const high=2**(n-1),end=2**n,odd=0xaaaaaaaa,even=0x55555555,pad=BigInt((n>>1)+6);
 for(let w=high+1;w<end;w+=2){
  if(!(w&odd)||!(w&even))continue;
  count++;let t=0,s=BigInt(w)<<pad;
  while(!(s&(s>>1n)&(s>>2n))){
   s=(s<<1n)^(s>>1n);t++;if(t>Number(pad))throw Error("padding");
  }
  hist[t]++;
  if(t>best){best=t;wins=[];}
  if(t===best)wins.push(w);
 }
 return {n,best,count,hist:hist.slice(0,best+1),number:wins.length,wins:wins.slice(0,100)};
}

for(let n=8;n<=24;n+=2){
 const D=n-1,p=((D-1)>>1)&1,z=run(n);
 for(let s=0;D>4*s+4-4*p;s++)if(BigInt(z.hist[z.best-s])!==count(p,s))
  throw Error(JSON.stringify([n,s]));
}
console.log([0,1].map(p=>Array.from({length:6},(_,s)=>count(p,s).toString())));
~~~
