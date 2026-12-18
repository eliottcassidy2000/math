# The least live depth-six affine drift is 30: one infinite admissible tape

Build on [Hadamard's exact cap at physical gap 100](https://github.com/eliottcassidy2000/abstract-structures/blob/81cfcc548fd33ff07e62fdf9d8a204ba8930938e/abstract-concepts/gilbreath-depth-six-affine-drift-gap100-wheel.md). Removing the physical cap gives a different question: is there ONE fixed two-height affine tape whose every prefix is admissible at every prime? Yes, already with the smallest possible positive drift, 30. This is a prime-wheel theorem, not an actual infinite prime run or a Gilbreath proof.

Use phase mask b=23 (read bits little-endian); there are three marked bits among the even positions and one among the odd positions, so the sixfold cyclic Pascal XOR is exactly 1. It has four ones total. In block t≥0 use gaps 30(t+U) and 30(t+V) according to b, where

```
U=1904700, V=7496911.
```

Write s_r for the first r heights of the normalized block at t=0, and take B=4(U+V). The normalized position at phase r (0≤r<8) is Q_r(t)=4t²+(B−4+r)t+s_r. The unnormalized offset is 30Q_r(t). At primes dividing 30 all offsets are zero. At any other prime p, a normalized start c avoids 0 for every t and phase iff the eight discriminants Δ_r−16c are nonzero nonsquares, with Δ_r=(B−4+r)²−16s_r. This condition does not choose a common integer start, only a nonempty local start set at every p.

**Large-prime tail.** For any p≥600000 and any Δ_r, deduplicate their shifts, leaving d≤8. Sum ∏(1−χ(x+Δ)) over x, where χ is the quadratic character (χ(0)=0). Expansion and the [multiplicative Weil bound](https://fanchung.ucsd.edu/wp/sum.pdf) give at least p−[d·2^(d−1)−(2^d−1)]√p ≥ p−769√p. Removing the ≤d zero-shift inputs costs at most d·2^(d−1)≤1024. The remainder is positive at 600000 and increases thereafter. Thus this tail is uniform in U,V, including when some shifts coincide. Away from primes dividing differences of distinct integer Δ_r, the fraction of admissible starts is 2^(−d)+O(p^(−1/2)) for the number d of distinct integer shifts.

**Finite replay.** Here is an independent square-table check of the fixed pair; the number of checked primes is 49095. It uses no floating tolerances. The largest first good shift is 360.

```js
const M=600000, mark=23, U=1904700, V=7496911;
const composite=new Uint8Array(M+1);
const mod=(x,p)=>(x%p+p)%p;
function chi(x,p){
  x=mod(x,p); let y=1;
  for(let n=(p-1)>>1;n;n>>=1,x=x*x%p)if(n&1)y=y*x%p;
  return y;
}
let checked=0,maxFirst=0;
for(let p=2;p<=M;p++){
  if(composite[p])continue;
  for(let j=p*p;j<=M;j+=p)composite[j]=1;
  if(p<7)continue;
  const u=U%p,v=V%p,A=4*(u+v)-4,D=[];
  let s=0;
  for(let r=0;r<8;r++){
    D.push((A+r)**2-16*s);
    s+=((mark>>r)&1)?v:u;
  }
  let x=0;
  while(x<p && !D.every(y=>chi(y+x,p)===p-1))x++;
  if(x===p)throw Error('fatal prime '+p);
  checked++;maxFirst=Math.max(maxFirst,x);
}
if(checked!==49095||maxFirst!==360)throw Error([checked,maxFirst]);
```

**Sharpness and target.** An infinite even-gap tape must have even drift. The cited mod-3 and mod-5 exclusions (caps 9 and 23) force the drift to be divisible by their product, giving 30 as the minimum positive drift. Every finite prefix of the displayed tape is therefore an admissible prime tuple. Under Dickson, each fixed prefix occurs infinitely often as consecutive prime gaps: first assign each intervening omitted offset a distinct auxiliary prime larger than the span, force that single value divisible by it via CRT, and apply Dickson on the resulting progression. Existing admissibility survives because primes dividing the progression modulus avoid all prescribed offsets, and the progression multiplier is invertible at all other primes. This is a statement about variable physical caps and fixed finite prefix lengths, not a counterexample to a bounded-gap result, a claim of an actual infinite run, or a failure of the prime-2 wall.
