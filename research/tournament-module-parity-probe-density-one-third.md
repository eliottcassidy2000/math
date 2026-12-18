# One third of prime-power precisions see the odd/even observer split

The [integral module Smith factors](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-module-probe-lattice-exact-smith-factors.md) yield an exact count across precisions, not just at mod 128 or 512. Fix a prime p. Compare odd and even module sizes with the same number of available nonleading coefficient directions, large enough not to truncate the read bank at the given precision. In the **generated integral response lattice**, odd sizes need exactly one more initial probe than even sizes at **one third** of all exponents e for the modulus p^e. At every other exponent their initial probe counts agree. The count through E is E/3+O_p(log(E+2)).

Also, if G_odd(e) and G_even(e) are the generated residue groups, then
```
v_p(|G_odd(e)|/|G_even(e)|)
   = number of exceptional precision levels 1,…,e
   = e/3+O_p(log(e+2)).
```
This is a statement about the entire generated difference lattice. It does not assert that every difference is one actual pair or that fewer (possibly nonlinear) reads cannot distinguish the actual module set.

## The exceptional intervals are disjoint

Write
```
a_r=v_p(2(r−1)!(2r−1)!),   δ_r=v_p(r).
```
At level e the odd read r contributes a factor precisely if a_r<e; the even one contributes if a_r+δ_r<e. This criterion applies to the **initial** bank because the integer Newton diagonalization has a lower-triangular row change: truncating to the first r rows preserves exactly the first r diagonal factors. The divergence intervals in e are
```
I_r = {a_r+1,…,a_r+δ_r}.
```
They do not overlap. Indeed
```
a_(r+1)−a_r = v_p(r)+v_p(2r)+v_p(2r+1) ≥ δ_r.
```
The difference in bank sizes is therefore either zero or one. The ratio of group orders follows directly by summing the exact positive parts of e−a_r and e−(a_r+δ_r): their difference counts how much of I_r lies below e. With a fixed number d of coefficient directions the same identity holds exactly after restricting to r≤d; for the asymptotic let d increase enough to include all contributing intervals.

Legendre's formula gives a_r=3r/(p−1)+O_p(log(r+2)), so the last relevant r is (p−1)E/3+O_p(log(E+2)). Summing the interval lengths gives Σ_(r≤R)v_p(r)=v_p(R!)=R/(p−1)+O_p(log(R+2)); the final partial interval costs at most O(log E). This proves the density and the error. Even though the local gaps depend on p, the two factorials contribute the factor 3 and the parity term contributes exactly the factor 1. For any fixed finite collection of primes, the generated-size ratios multiply by CRT; the same integral coefficient coordinates are used at every prime.

For p=2 the marked location is especially explicit:
```
a_r=3r−2−2 s_2(r−1), δ_r=v_2(r),
```
where s_2 is binary digit sum. Thus r=4 gives e=7,8: odd modules can see the fourth direction at 128 and 256, before even modules see it at 512. This matches the [actual four-read witnesses](https://github.com/eliottcassidy2000/math/blob/06e190b24122bf59173b0827f67f93c07aeef1ad/research/tournament-module-mod512-even-first-bit-two-cycle-packing.md). A rung r=2^k contributes a consecutive band of exactly k precisions, starting at e=3·2^k−2k−1. This makes the dyadic plateaus explicit but does not extend those actual-pair witnesses to all levels.

## A separate finite physical check: the one-apex size-17 witness is sharp in its family

The [size-17 fifth observer](https://github.com/eliottcassidy2000/math/blob/e58e698ec4a2b5c29dddb7fa845aa4b0b994a81a/research/tournament-module-fifth-observer-actual-apex-witness-and-padding.md) is the first within the one-apex transitive-spine family. I exhaustively compared the first five evaluations mod 4096 for every apex mask at sizes 11–16. The numbers of distinct first-four registers are 265, 515, 1037, 2047, 4116, 8179 respectively; none splits at the fifth. Below 11 there are fewer than five integral coefficient directions. At 17 the first split is the known pair 8739,9699. This is not an upper or lower bound for arbitrary modules at sizes 11–16.

The quick replay counts ordered apex endpoints by lag: at lag g the mask z&~(z>>g), truncated to the legal starts, supplies the number of beaten-to-beating endpoint pairs. The intervening choices are then the even binomial coefficients.
```js

function apexCensus(n){
 const f=[1,1,2,6,24],memo=new Map,K=1<<(n-1);
 const bin=Array.from({length:n},(_,i)=>Array.from({length:i+1},(_,j)=>j===0||j===i?1:0));
 for(let i=1;i<n;i++)for(let j=1;j<i;j++)bin[i][j]=bin[i-1][j-1]+bin[i-1][j];
 for(let z=0;z<K;z++){
  const C=new Int32Array(n+1);C[n]=1;
  for(let g=1;g<=n-2;g++){
   let u=z&~(z>>g)&((1<<(n-1-g))-1);
   let h=0;while(u){u&=u-1;h++;}
   for(let j=0;j<g;j+=2)C[n-2-j]+=2*h*bin[g-1][j];
  }
  const read=f.map((w,j)=>C.reduceRight((s,c)=>(s*(j+1)+c)&4095,0)*w&4095);
  const k=read.slice(0,4).join(),x=memo.get(k);
  if(x&&x[1][4]!==read[4])return [n,memo.size,x,[z,read]];
  if(!x)memo.set(k,[z,read]);
 }
 return [n,memo.size];
}

const R=Array.from({length:7},(_,i)=>apexCensus(11+i));
if(JSON.stringify(R.slice(0,6))!=="[[11,265],[12,515],[13,1037],[14,2047],[15,4116],[16,8179]]")throw Error("early apex split");
if(R[6][2][0]!==8739||R[6][3][0]!==9699)throw Error("size 17");
```

This ties the finite height ledger to genuine shared Smith coordinates and separates generation from individual realization. It does not provide a cross-prime geometric descent or prove Chan–Pak.
