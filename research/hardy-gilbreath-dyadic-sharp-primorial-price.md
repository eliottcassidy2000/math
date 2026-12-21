# The sharp logarithmic cost of a hot mod-3 cone is a dyadic staircase

Continue [Littlewood's primorial price](https://github.com/eliottcassidy2000/math/blob/2cc1ca7b046ecdda2c100fbbd8fe9546909e1482/research/littlewood-gilbreath-primorial-price-of-sharp-two-wheel-cooling.md) and [Euclid's midpoint barrier](https://github.com/eliottcassidy2000/math/blob/8a5570a24b3ab4f8e37302f7cb2cf0176dd4a5cf/research/euclid-gilbreath-midpoint-barrier-fermat-wheel-cutoff.md). Consider positive even gaps from the arithmetic progression A,(A+B)/2,B (all even), with A<B, 3 dividing B but not A. A depth-t cone is hot if its normalized apex is 2 when the alphabet is normalized to {0,1,2}. Require the t+2 prefix offsets to omit a residue class modulo **every** prime. This is a wheel model, not an assertion of prime occurrence.

Let B_min(t) be the smallest long gap in this model, and let H be the largest power of two at most t. For t≥2,
    
    P = product of primes ≤ H+1
    M = product of primes H+1 < p ≤ t+2
    P divides every feasible B, and
    P ≤ B_min(t) ≤ 8M+4P.
    
In particular **log B_min(t) = H+o(H)** uniformly throughout each dyadic block H≤t<2H. The ratios log B_min(t)/t have liminf 1/2 and limsup 1. The unrestricted run-length pigeonhole lower bound loses almost a factor of two on the logarithmic scale at the power-of-two depths.

## Why the long run cannot be balanced at will

A hot cone contains no midpoint by the midpoint barrier. There is at most one A, since two short steps would hit all residues modulo 3. With none, a positive-depth apex is zero. With one A at index k (start at 0), the apex is twice the parity of the coefficient of X^k in (1+X)^t. The binary expansion factors this polynomial over F₂ into the distinct factors 1+X^(2^j), so a hot index k must be a binary submask of t. Exactly one of k and t−k carries the largest binary bit H, so at least one run of B has length at least H. The H+1 offsets on a long run fill every prime wheel p≤H+1 unless p divides B. This yields P, improving the purely balanced-run bound.

## Match that cost without dividing by the full primorial

Take the word B^H A B^(t−H). Choose B as the least multiple of 4P strictly above 8M. The interval (HB,HB+B) contains a multiple 4jM with j not divisible by 3, since the largest gap between such multiples is 8M. Set A=4jM−HB. Then 0<A<B, A and B are multiples of four, and A is not divisible by 3 (3 divides P but not M). At each p≤H+1, each run is stationary modulo p, with at most two residues overall, and p=2 sees just one. At each band prime p dividing M, the starts of the two runs agree because HB+A is zero modulo p. The two sets of offsets there are nested initial segments of multiples of B, the longer having at most H+1 elements. They cannot fill the wheel. Primes above t+2 have more classes than offsets. Finally k=H is a submask, so the apex is hot. This uses one CRT alignment of two run starts rather than multiplying B by every prime in both bands.

By the [prime number theorem in Chebyshev-theta form](https://math.nyu.edu/~goodman/teaching/NumberTheory/notes/PrimeNumberTheorem.pdf), log P=H+o(H) and log M=t−H+o(H) uniformly for H≤t<2H. Thus the explicit upper bound matches the lower one even at the right-hand edge of each dyadic block. The proof is unconditional for fully admissible words. A Dickson-style passage to consecutive primes would be conditional, and no estimate for unrestricted prime gaps or for the Gilbreath leading wall follows.

## Exact replay

The following directly checks all finite wheels and the actual integer difference recursion at depths 2 through 256 for the explicit witness:
```js
const prime=n=>{for(let p=2;p*p<=n;p++)if(n%p===0)return false;return n>=2;};
for(let t=2;t<=256;t++){
 let H=1;while(2*H<=t)H*=2;
 let P=1n,M=1n;const ps=[];
 for(let p=2;p<=t+2;p++)if(prime(p)){
  ps.push(p); if(p<=H+1)P*=BigInt(p);else M*=BigInt(p);
 }
 const B=4n*P*(8n*M/(4n*P)+1n), unit=4n*M, x=BigInt(H)*B;
 let j=x/unit+1n;if(j%3n===0n)j++;
 const A=j*unit-x;
 if(A<=0n||A>=B||A%3n===0n||(A+B)%4n)throw Error("palette");
 for(const q of ps){
  const p=BigInt(q),R=new Set([0n]);let s=0n;
  for(let i=0;i<=t;i++){s=(s+(i===H?A:B))%p;R.add(s);}
  if(R.size===q)throw Error("wheel");
 }
 const w=Array(t+1).fill(2);w[H]=0;
 for(let k=t;k>0;k--)for(let i=0;i<k;i++)w[i]=Math.abs(w[i]-w[i+1]);
 if(w[0]!==2)throw Error("not hot");
}
```
