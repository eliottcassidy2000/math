# Typical binary plateau phases and sharp wheel coefficients through depth 21

For a binary plateau phase S at fold depth d=k−1, write P for the least power of two greater than k. For an odd step a, R_b(a) is the longest circular run of symbol b when read along step a. The [forced-prime wheel coefficient](https://github.com/eliottcassidy2000/math/blob/04b510ac6e6383a0106244a5ce81b7a97425d1c0/research/ramanujan-gilbreath-binary-plateau-optimal-phase-and-logarithmic-wheel-price.md) is the mean over odd a of 1/(1+min(R_0,R_1)). Denote it by κ(S).

For S uniformly chosen from the 2^k phases, as k increases,
```
(log₂ k) κ(S) → 1 in probability.
```
More quantitatively, with probability tending to one, **every** odd step has both runs of length at least floor(log₂ k−log₂ log₂ k−1). This improves the previous existence bound by one log-log term. It is not a lower bound for the optimal phase.

## One-decade correction via starts of runs

For each odd step and arbitrary starting site, the first k decimated bits are uniformly independent. Indeed translation and odd decimation permute the solution set of (E−1)^k S=1, as in the previous phase argument.

Put L=log₂ k and l=floor(L−log₂ L−1). In a block of length 2^l+l, count occurrences of the pattern 0 followed by l ones. There are 2^l possible starts, giving expectation 1/2. Occurrences with starting distance at most l are incompatible; other occurrences are independent. Thus the variance is at most 1/2, and the second moment bound gives probability at least 1/3 of a hit in a block. The complementary pattern works the same way.

Partition the first k decimated bits into independent blocks of that length. There are at least (2−o(1)) L blocks. The probability of a missed symbol at any step is at most 2k(2/3)^((2−o(1))L)=o(1). This gives the stated all-step lower bound on run lengths, and the upper bound (1+o(1))/L on κ for a random phase.

Conversely for any fixed ε>0, a given step has a zero run of length at least ceil((1+ε)L) with probability at most P·2^(-ceil((1+ε)L))=O(k^-ε), by a union bound over starts. The expected fraction of such bad steps is O(k^-ε), so with high probability that fraction is o(1). On the other steps min(R_0,R_1)≤(1+ε)L, giving the matching lower bound in probability as ε tends to zero.

## Exact finite extension

As in the earlier result, the counts are for marked phases, not orbits. The depth-14 row is a regression against the published full census.

| Fold depth | Period | Minimum κ | Optimal marked phases | One phase |
|---:|---:|---:|---:|---|
| 14 | 16 | 1/5 | 64 | 1110101101100001 |
| 15 | 32 | 1709/10080 | 256 | 00101011000000001101010011111111 |
| 16 | 32 | 149/840 | 512 | 11010100110000000111111001101010 |
| 17 | 32 | 613/3360 | 512 | 01011001100000000011111111100110 |
| 18 | 32 | 97/560 | 1024 | 10101111110110000001010001100011 |
| 19 | 32 | 1171/6720 | 512 | 00100011111110000000111011010101 |
| 20 | 32 | 11/60 | 512 | 10100101100111100000010100111110 |
| 21 | 32 | 257/1440 | 512 | 11110001100111000000001001101111 |

A Gray-code walk changes one initial bit per phase. Extend the changed bit by the homogeneous recurrence and XOR its mask into the current phase. For each odd step, intersect successive rotated masks for each color until at least one becomes empty. This computes the exact minimum of the two cyclic run lengths. Step a and −a give the same run lengths, and all scores use an integer common denominator. The initial affine phase and every homogeneous update are computed directly from the binomial support modulo two.

```js

const gcd=(a,b)=>b?gcd(b,a%b):a;
function opt(k){
 let P=1;while(P<=k)P*=2;
 if(P>32)throw Error("word too long");
 const mask=P===32?-1:(1<<P)-1;
 const J=Array.from({length:k},(_,i)=>i).filter(i=>(i&k)===i);
 function extend(i,constant){
  let x=i;for(let j=0;j+k<P;j++){let bit=constant;for(const a of J)bit^=x>>>(a+j)&1;x|=bit<<(j+k);}return x;
 }
 const diff=Array.from({length:k},(_,i)=>extend(1<<i,0));
 const den=Array.from({length:P/2+1},(_,i)=>i+1).reduce((x,y)=>x*y/gcd(x,y),1);
 const v=Array.from({length:P},(_,i)=>i+2<=P/2+1?den/(i+2):0);
 const r=(n,a)=>((n>>>a)|(n<<(P-a)))&mask;
 let word=extend(0,1),best=Infinity,n=0,w=0;
 for(let i=0;i<2**k;i++){
  if(i){const j=31-Math.clz32(i&-i);word^=diff[j];}
  let total=0;
  for(let a=1;a<P/2;a+=2){
   const W=word,Q=(~word)&mask;let L=W,R=Q,t=0;
   while(true){const u=L&r(W,(t+1)*a%P),v=R&r(Q,(t+1)*a%P);if(!u||!v)break;L=u;R=v;t++;}
   total+=v[t];
   if(total>best)break;
  }
  if(total<best){best=total;n=1;w=word;}
  else if(total===best)n++;
 }
 // Step a and -a have identical longest runs.
 const D=den*(P/4), g=gcd(best,D);
 const example=Array.from({length:P},(_,i)=>w>>>i&1).join("");
 return {k,P,best:best/g,den:D/g,n,example};
}
for(const want of [{"k":15,"P":16,"best":1,"den":5,"n":64,"example":"1110101101100001"},{"k":16,"P":32,"best":1709,"den":10080,"n":256,"example":"00101011000000001101010011111111"},{"k":17,"P":32,"best":149,"den":840,"n":512,"example":"11010100110000000111111001101010"},{"k":18,"P":32,"best":613,"den":3360,"n":512,"example":"01011001100000000011111111100110"},{"k":19,"P":32,"best":97,"den":560,"n":1024,"example":"10101111110110000001010001100011"},{"k":20,"P":32,"best":1171,"den":6720,"n":512,"example":"00100011111110000000111011010101"},{"k":21,"P":32,"best":11,"den":60,"n":512,"example":"10100101100111100000010100111110"},{"k":22,"P":32,"best":257,"den":1440,"n":512,"example":"11110001100111000000001001101111"}]){
 const got=opt(want.k);
 if(JSON.stringify(got)!==JSON.stringify(want))throw Error(JSON.stringify(got));
}
```

κ controls the leading exponential cost of the forced prime divisor for a fixed phase as the rail length grows, and by the [full-period density result](https://github.com/eliottcassidy2000/abstract-structures/blob/980e9855c6bb682f4941d6d02dc8ca166fcb3e9d/abstract-concepts/gilbreath-binary-site-shift-density-prime-wheel.md) it also controls the leading full-CRT density. Neither assertion estimates the least positive admissible shift or proves that the candidate sites are consecutive primes.
