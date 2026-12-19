# Rule 150: the exact discrepancy bit that density forgets

[Euclid's fixed-seed decomposition](https://github.com/eliottcassidy2000/abstract-structures/blob/ebdebb4926d2ecb44e0004b1894abc2b1e587c3d/abstract-concepts/rule150-stationary-center-aperiodicity-and-exact-balance.md) writes the observed bit at time Mq+r as A_r XOR B_r g(q), with M a power of two larger than the finite support radius and g(q)=v₂(q+1) mod 2. Density alone does not see the difference between bounded and logarithmically growing prefix discrepancy. There is one additional integer to keep:

```
d = sum_(r<M) (1−2A_r) B_r.
```

It is exactly the change in the number of ones in a full block when the valuation clock flips. Let ρ be the center density, U(T) the number of ones at times 0 through T−1, and let Z(q)=sum_i (−1)^i bit_i(q). Then, for 0≤r<M,

```
U(Mq+r) − ρ(Mq+r)
  = −d Z(q)/3 + sum_(i<r) (A_i XOR B_i g(q)) − ρr.
```

Indeed, the sum S(q) of (−1)^v₂(n) for 1≤n≤q satisfies S(q)=ceil(q/2)−S(floor(q/2)) by separating the odds. Subtract q/3 and iterate to get S(q)−q/3=2Z(q)/3. Since g(t)=(1−(−1)^v₂(t+1))/2, the valuation clock has discrepancy −Z(q)/3. Adding the finite incomplete block proves the formula.

**Consequences.** A fixed seed has bounded discrepancy from its own density on all intervals iff d=0. If d≠0, the maximum absolute aligned prefix discrepancy at Mq with 0≤q<2^k is exactly |d| ceil(k/2)/3: turn on only the even-indexed bits. Including unaligned times shifts this maximum by at most M. Nevertheless, any aligned dyadic interval of length M2^k has absolute discrepancy at most 2|d|/3. In such an interval, q→q+1 on the coarse clock changes Z by +1 or −2 (depending on the parity of its trailing ones), and the common shift k contributes just a sign. Thus uniformly bounded error on all aligned dyadic blocks does **not** imply bounded prefix error. Doubling M changes d to −d, because g(2q)=0 and g(2q+1)=1−g(q); the criterion and coefficient do not depend on the chosen admissible dyadic scale.

**Same minimum radius, distinct fair controls.** At radius five there are six fair reflection masks; measured at the origin with center bit zero, they split 3–3 by bounded discrepancy. A mask x has bit j−1 set precisely when sites j and −j differ.

| Mask | Nonnegative support | d |
|---:|---|---:|
|19|1,2,5|0|
|23|1,2,3,5|3|
|25|1,4,5|0|
|26|2,4,5|−3|
|29|1,3,4,5|−3|
|30|2,3,4,5|0|

For Euclid's {1,2,5}, every aligned length-eight block has exactly four ones, and the signed prefix excess 2U(T)−T takes values from −1 to 2, both attained in its first block. The signed interval excess can therefore reach 3 but never exceed it in magnitude. For {1,2,3,5}, every aligned dyadic interval with length divisible by eight is within two ones of half, yet a prefix of length 8(4^k−1)/3 has exactly k fewer ones than half. These are all public finite-seed Rule 150 controls. They prove nothing about the Rule 30 prizes or the actual prime-input Gilbreath wall.

Archive lenses: [Pascal address selectors](https://github.com/eliottcassidy2000/math/commit/8c39cec) suggest testing alternating digit addresses rather than just powers of two; [signed Collatz carry charts](https://github.com/eliottcassidy2000/math/commit/5f69ab0) suggest carrying a sign through each radix reduction; [the exact Gilbreath endpoint pivot](https://github.com/eliottcassidy2000/math/commit/74a8ec77288be633dcfe2f570503c8278637f462) highlights which statistic must travel across a boundary. Here the statistic is the full-block difference d, not the mere presence of a valuation clock.

## Exact replay

~~~js

function scan(W){
 let M=1;while(M<=W)M*=2;
 const A=[],B=[];let q=1n<<BigInt(M);
 for(let r=0;r<M;r++){
  let a=0,b=0;for(let j=1;j<=W;j++){
   a|=Number((q>>BigInt(M+j))&1n)<<(j-1);
   b|=Number((q>>BigInt(2*M-j))&1n)<<(j-1);
  }
  A.push(a);B.push(b);
  q=(q<<1n)^q^(q>>1n);
 }
 return [M,A,B];
}

const par=x=>x.toString(2).split("1").length%2^1, [M,A,B]=scan(5);
const g=q=>{let b=0;while(q&1){b^=1;q>>=1;}return b;};
const T=q=>{let d=0,u=1;while(q){d+=u*(q&1);q>>=1;u=-u;}return d;};
const result=[];
for(let x=16;x<32;x++){
 const a=A.map(v=>par(v&x)), b=B.map(v=>par(v&x));
 const d=b.reduce((s,v,i)=>s+v*(1-2*a[i]),0);
 if(3*a.reduce((s,v)=>s+v,0)+d!==12)continue;
 let cur=0,lo=0,hi=0;
 for(let t=0;t<65536;t++){
  const q=t>>3,r=t&7,z=g(q);
  let p=0;for(let i=0;i<r;i++)p+=2*(a[i]^(b[i]&z))-1;
  if(3*cur!==-2*d*T(q)+3*p)throw Error("prefix discrepancy");
  cur+=2*(a[r]^(b[r]&z))-1;lo=Math.min(lo,cur);hi=Math.max(hi,cur);
 }
 result.push([x,d,lo,hi]);
}
if(JSON.stringify(result)!=="[[19,0,-1,2],[23,3,-15,13],[25,0,-2,1],[26,-3,-14,14],[29,-3,-13,14],[30,0,-2,1]]") throw Error(JSON.stringify(result));
console.log(result);

~~~
