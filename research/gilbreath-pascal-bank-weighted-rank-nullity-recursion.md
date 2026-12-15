# Exact weighted rank and nullity of an erased Pascal bank

This extends the exact Poisson recovery and minimal-circuit recursions from the seminar. Instead of just deciding whether a marked binary carry can be recovered, it computes the distribution of the number of undetermined bits, with arbitrary fixed independent read reliabilities. It does not assume or assert any prime-gap randomness.

## Formula

On a clock of power-of-two size J, label j has column z^j modulo (1+z)^h over F2. Give it weights A_j for absent and B_j for present. The partition function is the sum over all selected sets S of their product weight times t^rank(S) q^(|S|-rank(S)). For erasures choose A_j=1-p_j, B_j=p_j.

Pair labels j,j+M, M=J/2, with weights (a,b),(c,d). Let s=ad+bc.

- If h <= M and h>0: send (ac,s+qbd) to the bank (M,h).
- If h > M and h<J: send (ac+ts,tbd) to the bank (M,h-M).
- At h=0 multiply A_j+q B_j; at h=J multiply A_j+t B_j.

Below half, the two columns coincide; simultaneous occupancy contributes one immediate nullity bit with no additional rank. Above half, reduction modulo (1+z)^M gives the independent basis z^j for the occupied pairs. A doubly occupied pair contributes the sum of its two columns, namely (1+z)^M z^j since z^M=1+(1+z)^M. Dividing by that power leaves precisely the smaller bank. Each occupied pair therefore pays one immediate rank unit, and the double flag is retained for residual decisions. In particular, one must neither discard the flag nor count it as an immediate nullity unit. This proves the recurrence. It uses O(J) ring operations at fixed t,q and need not enumerate erasure masks. At t=1 the coefficient of q^k is the probability of exactly k hidden bits.

## Mixed local inputs

For a label carrying N physical losses, use A=P(N=0), B=sum_(n>=1) P(N=n) q^(n-1); for Poisson mean lambda this is exp(-lambda)(exp(lambda q)-1)/q, regular at zero. Local collisions pay nullity without changing the reduced column. The same rule works for multiple independent physical rows sharing an address, and a disjoint first-level block with correlated members may provide any four joint weights W00,W10,W01,W11. Replace ac,s,bd by W00,W10+W01,W11. Independence is required *between* those supplied blocks, not within them. This is a small common-frame interface: an unconditional collision average alone would lose the coupling to the outgoing flag.

There is also a reliability-design application. To minimize an objective E[q^D] with fixed q>1 by upgrading one given read (D is hidden dimension), run at t=1 and differentiate the arithmetic tree backward. This gives every exact single-read sensitivity in O(J) arithmetic. The objective is affine in each Bernoulli parameter with the others fixed, so multiplying the sensitivity by the proposed probability decrease gives the exact gain, not a first-order approximation. The same construction at q=0 ranks upgrades by exact recovery probability instead (maximize it). Multiple simultaneous changes need not add.

Archive counterparts: [physical read-bank distance](https://github.com/eliottcassidy2000/math/blob/6048adbbe867d5d23aec11535639dfffc66996d0/research/gilbreath-arbitrary-terminal-bank-exact-distance.md) optimizes over min-plus weights; [unequal reliability](https://github.com/eliottcassidy2000/math/blob/17ce170a36140fa85df7f716d709aaeabadd48c0/research/gilbreath-heterogeneous-erasure-moving-seam.md) detects concentration missed by one mean; [first four-column correction](https://github.com/eliottcassidy2000/math/blob/32827e6489efb9535cc50f9097938c49ee80d4b6/research/gilbreath-moving-erasure-seam-first-four-column-correction.md) prices the earliest circuit. The present recurrence includes overlaps without treating circuits as independent.

## Replay

108 exact weighted evaluations against 3,349,536 directly ranked subsets, clock size through 16.

```js
function evalBank(bank,h,t,q){
 const n=bank.length;
 if(h===0||h===n)return bank.reduce((v,[a,b])=>v*(a+(h===0?q:t)*b),1n);
 const m=n/2, upper=h>m, next=[];
 for(let i=0;i<m;i++){
   const [a,b]=bank[i], [c,d]=bank[i+m], s=a*d+b*c;
   next.push(upper?[a*c+t*s,t*b*d]:[a*c,s+q*b*d]);
 }return evalBank(next,upper?h-m:h,t,q);
}
function rank(cols){
 let d=0, pivot=[];
 for(let x of cols)while(x){
  const j=31-Math.clz32(x);
  if(pivot[j])x^=pivot[j];else{pivot[j]=x;d++;break;}
 }return d;
}
let checks=0, subsets=0;
for(const n of [1,2,4,8,16])for(let h=0;h<=n;h++)
for(let z=0;z<3;z++){
 const b=Array.from({length:n},(_,j)=>[1n+BigInt((5*j+z)%7),BigInt((3*j+2*z+1)%8)]);
 const col=b.map((_,j)=>Array.from({length:h},(_,i)=>(i&j)===i?1<<i:0).reduce((x,y)=>x|y,0));
 const t=BigInt(z+2),q=BigInt(5-z);let exact=0n;
 for(let mask=0;mask<1<<n;mask++){
  let w=1n,c=[];
  for(let j=0;j<n;j++){const e=(mask>>j)&1;w*=b[j][e];if(e)c.push(col[j]);}
  const d=rank(c);exact+=w*t**BigInt(d)*q**BigInt(c.length-d);subsets++;
 }
 if(exact!==evalBank(b,h,t,q))throw Error([n,h,z]);checks++;
}
console.log({checks,subsets});
```
