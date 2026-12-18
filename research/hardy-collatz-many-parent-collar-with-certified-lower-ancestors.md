# The exact parent collar when each branch must have lower odd ancestors

Extend the [signed many-parent collar](https://github.com/eliottcassidy2000/math/blob/3403b2c907df9adb402bc4d35289f6e10d1f45de/research/collatz-signed-fresh-join-exact-multiple-parent-collar.md), which only asks for an unbounded backward continuation, by requiring its **first d backward moves to decrease strictly**. This is a marked fresh-rival constraint, not a convergence assertion.

Use the signed accelerated map T_s(x)=(3x+s)/2^v₂(3x+s), s=±1. Take any positive odd target z prime to 3; write its parent list as x_j=(B4^j−s)/3 from the signed inverse-ray table. For d≥1 the exact statements are:

- Parents with d successive smaller positive odd ancestors occupy one class of indices j modulo 3^d.
- If the last of those ancestors must also admit any further odd predecessor, delete one of its three child classes modulo 3^(d+1). The remaining index gaps alternate 3^d and 2·3^d.
- Consequently the sharp shifted-height ratio for t such parents is `4^(3^d(t−1))` without the final predecessor requirement, and `4^(3^d floor(3(t−1)/2))` with it. Ratios use 3x+s. Both sharp values are attained for the given target and rail, by taking an interval of eligible indices starting sufficiently far out.

For one required smaller ancestor whose own predecessor is still available, two eligible parents require a 64-fold shifted-height span, and three require **262,144-fold**, versus 4-fold and 64-fold in the bare eligible-parent collar.

## Proof

Apart from the fixed point x=1 on the minus rail, the only smaller inverse is the one-halving inverse w=(2x−s)/3: exponents at least two give w≥x. Iterating this inverse shifts away the affine term, `w_i+s=(2/3)^i(x+s)`. It gives d integral odd steps iff 3^d divides x+s; positivity and strict decrease hold on the eligible larger parents. More precisely, once d≥1 the condition implies x>1 for both rails except the excluded minus fixed point, which corresponds to x−1=0. The terminal predecessor condition is
`2^d ((x+s)/3^d) ≢ s (mod 3)`,
because it says w_d is not divisible by 3.

The named index map j↦x_j is bijective at each 3-adic precision, as shown by the signed inverse-ray calculation: x_(j+c3^r)−x_j≡cs3^r mod 3^(r+1). So the first congruence selects a single j class, and the second removes exactly one of its three children. In the full integer progression even the admissible pattern is sharp: consecutive retained indices alternate gaps of 3^d and twice 3^d, and a block of t can start on its short gap. Since 3x_j+s=B4^j, this index bound is precisely the height ratio. The argument keeps the affine fixed-point shift and the last ancestor mark; neither a rank-only join nor an unmarked modular table sees both.

```javascript
function v3(x){let k=0;for(;x&&x%3n===0n;x/=3n)k++;return k}
function leg(x,s,d,live){const z=x+s,mod=3n**BigInt(d);return x>1n&&z%mod===0n&&(!live||((2n**BigInt(d)*(z/mod)-s)%3n)!==0n)}
let tests=0;
for(const s of [1n,-1n])for(const z of [1n,5n,7n,11n,17n,23n]){
 const a=(2n*z-s)%3n===0n?1n:2n,B=2n**a*z;
 for(let d=1;d<=4;d++)for(const live of [false,true]){
  const M=3**d,K=3*M,pass=[];
  for(let j=1;j<=2*K;j++){
   const x=(B*4n**BigInt(j)-s)/3n;
   if(leg(x,s,d,live)){
    let w=x;for(let i=0;i<d;i++){const w2=(2n*w-s)/3n;if(w2>=w||3n*w2+s!==2n*w||w2%2n!==1n)throw Error([s,z,d,j]);w=w2}
    if(live&&v3(w)>0)throw Error('terminal');pass.push(j)
   }
  }
  const gap=pass.slice(1).map((x,i)=>x-pass[i]);
  if(pass.length!==(live?4:6)||gap.some(x=>x!==M&&(!live||x!==2*M)))throw Error([s,z,d,pass])
  if(live&&gap.slice(1).some((x,i)=>x===gap[i]))throw Error('not alternating')
  tests++;
 }
}
return {tests,firstLiveCollars:[String(4n**3n),String(4n**9n)]}
```
