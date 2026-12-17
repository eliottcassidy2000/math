# A 16-phase tensor repair for the dyadic runner bank

This sharpens the [all-cubic recovery theorem](https://github.com/eliottcassidy2000/math/blob/eb9e80bedfd451296088ce2ffe3105d99b1feb2f/research/lonely-runner-dyadic-cubic-continuation-all-scales.md): over a fixed odd prime the cubic shifts can all live in a **bounded subgroup of the physical phase clock**, no matter how wide the clock becomes. The first nontrivial short subgroup has an exact one-pattern repair and an exact defect frequency.

## A marked Frobenius slice already selects the physical shifts

Let n=2^k and f(i+n/2)=−f(i), f(i)∈{−1,+1}. Given an odd prime p take q=p if p≡1 mod 4 and q=p² otherwise. Let H=min(n, 2^v₂(q−1)), D=n/H, and M=H/2. For a primitive n-th root ζ in characteristic p, η=ζ^D has order H and 1,ζ,…,ζ^(D−1) are independent over F_q. Indeed the order of q modulo n is D. Take the marked slice g(j)=f(Dj), j mod H.

For shifts Da,Db, write A_(a,b)(X) for the first-half polynomial of the sign product f(i)f(i+Da)f(i+Db). In the basis above, the coefficient on 1 of A_(a,b)(ζ) is exactly

    C_(a,b)(η) = sum_(0≤j<M) g(j)g(j+a)g(j+b) η^j.

This is an implication in the useful direction: a nonzero coordinate on the small board certifies the actual physical Fourier read, without reconstructing all the other slices. If the original singleton misses ζ, every slice misses η. By the short-clock support proof in the all-cubic theorem, g itself has a nonzero local cubic coefficient at every odd mode. Thus keep the full pair bank, but choose additional cubic orbits from shifts (0,Da,Db) only. On an odd mode the physical Boolean triple gives the sign cubic after subtracting lower-degree terms and inverting 2. Even modes were already covered by pairs.

In fact choose one such short pattern per missing F_p-Frobenius orbit of η for g. Same polynomial, same nonvanishing on all conjugates. The determinant estimate gives the upper bound floor(log_p(2(M/4)^(M/2))/ord_H(p)) for M≥2, using zero if no modes miss. This is a count of added translate **patterns**, not individual physical reads.

## Exact regime H≤16

At H≤8 the odd norm bound is at most 2 (and no odd prime can occur). At H=16 it is 32, so there can be at most one missing primitive mode unless p²≤32. But H=16 is unavailable at p=3,5. A single missing mode requires p≡1 mod 16, and the only such prime at most 32 is 17.

At p=17 there are 128 bad signed length-eight blocks out of 256, with exactly 16 bad blocks at each of the eight primitive roots. Every one of the 21 patterns (0,a,b), 1≤a<b≤7, repairs every bad block. In particular (0,D,2D) alone works on **every** antiperiodic clock in this regime. This does not claim that (0,1,2), without the stride, works at other primes or scales.

The defect test glues across the slices exactly: there is a global loss if and only if every one of the D slices loses the **same** primitive sixteenth root. The probability for a uniform antiperiodic mask is therefore exactly 8/16^D, and the missing space, when present, has dimension D over F_17. Both the loss and the one-pattern requirement are realized on every width n≥16. For instance use the same bad short mask (only coefficient at index 3 positive in its first half) in all D slices: the missing short root is 11. Uniform random masks have independent first halves on the slices; no independence of physical quarter-band signs is asserted.

### Exact replay in JavaScript

```js
const mod=x=>(x%17+17)%17;
const pow=(x,n)=>{let y=1;while(n--)y=mod(y*x);return y;};
let total=0;
for(let z=1;z<17;z++)if(pow(z,8)===16){
  let count=0;
  for(let b=0;b<256;b++){
    const f=Array.from({length:16},(_,i)=>
      ((b>>(i%8)&1)?1:-1)*(i<8?1:-1));
    const val=(a,c)=>{
      let t=0;
      for(let i=7;i>=0;i--)t=mod(t*z+f[i]*f[(i+a)%16]*f[(i+c)%16]);
      return t;
    };
    if(val(0,0))continue;
    count++;total++;
    for(let a=1;a<8;a++)for(let c=a+1;c<8;c++)
      if(!val(a,c))throw Error([z,b,a,c]);
  }
  if(count!==16)throw Error([z,count]);
}
if(total!==128)throw Error(total);
```

## What is recursive here

Kleene's second recursion theorem (see [Moschovakis](https://www.cambridge.org/core/journals/bulletin-of-symbolic-logic/article/abs/kleenes-amazing-second-recursion-theorem/7ABD80D4BC70EBD680F4656614C431DF0ED3B68343C1F9201E1EC2B73E4FEC68)) supplies a behavioral fixed point for a total computable transformation of program indices. In application to a certificate compiler, it can bind the same checker index to later invocations. It supplies neither termination nor a true numerical assertion. Here a genuine certificate of termination and soundness exists independently: if D>1 the checker moves to the strictly smaller clock H; if D=1 it uses the finite short-clock proof or replay. The label carried out is the stride D plus the selected local pattern. On returning from the smaller clock, multiply each shift label by D, rather than merely transfer a rank. In the base H=16 the entire obstruction is the shared missing root, not the unmarked fact that some slice fails.

The result upgrades how physical continuation reads are selected. It does not yet transfer a finite-grid certificate to the full Lonely Runner inequality. That transfer needs a safe-time or margin invariant, rather than a fixed point or recovery alone.

## The hidden 17-adic depth is exactly one

For each bad short slice the odd determinant part is 17, not a higher power: the bound is 32. Over Z_17 the eight primitive sixteenth roots lift uniquely, so the value of the short polynomial at its unique bad lifted root has valuation exactly one.

For the whole clock, let η be that lifted root and consider O=Z_17[X]/(X^D−η). Its reduction is irreducible by the same order computation, and it is unramified, so 17 is a uniformizer. Alternatively, to compute the first valuation directly, just use the free basis 1,X,…,X^(D−1) and its independence mod 17. Each coefficient of F in this basis has valuation exactly one when all slices share the loss. Thus F/17 reduces to a nonzero element of the residue field, hence is a unit in O. Every other block is already a unit. In the [pair-bank cokernel](https://github.com/eliottcassidy2000/math/blob/860b65c2936249ef1f35962f7d26f5f9033c26f0/research/lonely-runner-dyadic-pair-cokernel-and-escaping-primes.md), the prefactor (1−X)/2 is a 17-adic unit on these primitive blocks. Therefore the entire 17-primary defect is exactly (Z/17)^D, or zero. Enlarging the dyadic clock can multiply the number of missing directions, but it can never create hidden 17² divisibility.
