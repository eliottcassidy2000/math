# Six-mismatch primitive return and an all-order no-return gate

Continues the [positive-intercept cone](https://github.com/eliottcassidy2000/math/blob/af802fd449e384c5fc1d2e71f0b8ce4d984f0af5/research/ramanujan-collatz-primitive-return-positive-intercept-and-four-mismatch-closure.md), [Hadamard two-mismatch basin](https://github.com/eliottcassidy2000/each-problem/commit/0e883f6bbad2133130bc4e3e49e89af138e4bfb4), and [finite-seed compiler barrier](https://github.com/eliottcassidy2000/each-problem/commit/6de4cbe0336110071199c508efe0625c953083d5). This is a concrete two-register constraint, not a simulation of a universal machine by ordinary Collatz.

## A stronger dead cone at every positive excursion level

Let s be the odd-count difference, b the integer intercept in y=3^s x+b on a positive primitive count excursion. The earlier cone says that coalescence at its first count return requires b>0 until the final mismatch. A sharper dead cone is

    s>=2, 0<b<=3^(s-1).

At even b, both common steps b/2 and (3b+1-3^s)/2 remain below the same upper bound (or enter the already-dead nonpositive region). At odd b, a downward mismatch produces (b-3^(s-1))/2<=0, so it cannot be used on a coalescent excursion. An upward mismatch sends b to (3b+1)/2<=3^s, inside the dead cone at level s+1. Thus no viable path starting here can ever return downward from its current slope. It is a genuine infinite no-return gate, not a height cutoff. Equivalently the normalized ratio b/3^s at or below 1/3 in level >=2 is trapped. Any proposed two-counter simulation based on positive primitive returns must avoid this absorbing sector.

This classifies the first two positive odd gaps at **all primitive orders**. At d=1 the first slope-1 intercept is 2; its viable common steps reach only b=1,2. A downward mismatch from b=1 coalesces at two mismatches, while an upward mismatch enters the dead cone (s,b)=(2,2). At d=3 the first slope-1 intercept is 5 (odd). Immediate downward return gives gap 2, not zero; up enters (2,8). The common transitions at slope 2 are 8→8 or4, 4→2, and then the dead cone. No viable higher primitive coalescence exists. Negative excursions cannot coalesce by the earlier theorem. Consequently d=3 has no primitive coalescence at any order, although a nonprimitive composition can change the gap and later merge.

## Six mismatches restore the entire tested four-mismatch exclusion except 1 and 3

A primitive positive excursion with r positive and r negative mismatches is compiled by (k,s,b), starting (1,1,(3d+1)/2), where k counts mismatches taken. Common transitions keep (k,s) fixed as above. A positive mismatch is allowed when (k+s)/2<r; a negative mismatch is allowed only if s>1 or it is the terminal acceptance at k=2r-1,s=1,b=1. This visits the two primitive positive Dyck sign paths for r=3, +++--- and ++-+--, without expanding matching histories. Prune b<=0. Every transition corresponds to a literal parity cylinder, because extending the first site's parity by one bit is always possible and fixes the other site's parity from b.

For r=3 and odd d<=101, all reachable positive-state graphs close (42,357 distinct states, with only b<=0 pruned). Exactly 49 gaps accept, and only 1 and 3 are excluded. Every previously excluded residue d=7 mod16 in the range accepts. Independent literal count check of 417,792 starting residues compares every terminal-time weight up to 13 against the compiler; not a proof of closure by itself. Example d=7: starts 68 and 75 coalesce at 8 after eight shortcut steps, on a primitive six-mismatch path.

There is even an infinite explicit family of such restored gaps:

    k=2 mod18, k>=2;  d=(32*2^k+61)/27.

Since 2 has order 18 modulo 27 and 2^k=4 mod27, d is integral and d=7 mod16 (so four and two mismatches cannot suffice primitively). The first five mismatch signs ++-+- are consecutive. Their intercepts are
    (3d+1)/2, (9d+5)/4, (9d-7)/8,
    (27d-13)/16, (27d-61)/32=2^k.
The first four are odd where the next mismatch is required. At the last slope-1 register take k common even steps, reducing 2^k to 1. A negative mismatch then coalesces exactly in both value and count. Total length k+6. Each constructed finite word has an ordinary positive residue lift, but the lift varies with k; this is not an infinite orbit or universal-machine construction.

## Replay

```js
function close(d,r) {
 const Q=[[1,1,(3*d+1)/2]],seen=new Set();let hit=false;
 for(let i=0;i<Q.length;i++){
  const [k,s,b]=Q[i];if(b<=0||s<=0)continue;
  if(!Number.isSafeInteger(b)||b>10000000||i>500000)throw Error("unclosed");
  const key=[k,s,b].join();if(seen.has(key))continue;seen.add(key);
  const A=3**s;
  if(b%2===0)Q.push([k,s,b/2],[k,s,(3*b+1-A)/2]);
  else{
   if((k+s)/2<r)Q.push([k+1,s+1,(3*b+1)/2]);
   if(s>1)Q.push([k+1,s-1,(b-A/3)/2]);
   else if(k===2*r-1&&b===1)hit=true;
  }
 }
 return {hit,n:seen.size};
}
let no=[],n=0;
for(let d=1;d<=101;d+=2){let a=close(d,3);if(!a.hit)no.push(d);n+=a.n}
if(n!==42357||no.join()!=="1,3")throw Error("closure");
```

## Crosswalk and open boundary

- [Signed-power shadows](https://github.com/eliottcassidy2000/math/commit/e9b47f2e581bffc92ea2326eab6f42ea1b6c5ef3) and [named return addresses](https://github.com/eliottcassidy2000/math/commit/364127c874fbbcb11002bea878caf45359dde534) separate algebraic history from a named physical start; our finite cylinder checks retain exactly that distinction.
- [Lucas/Mersenne returns](https://github.com/eliottcassidy2000/math/commit/3e81b8657650234674de4893aa3acfe6108a29ac) motivates the exact power-of-two congruence at modulus 27, not a prime-density claim.
- [December affine survivor cones](https://github.com/eliottcassidy2000/math/blob/e6db0f793a4cf9ab7286f55cfcff687a601ad0ab/05-knowledge/results/collatz_affine_height_survivor_cones_20261209/README.md) motivate invariant pruning rather than time caps.

For counter-machine questions, the relative pair machine (s,b) has controlled choices on cylinders and an exact halting condition (1,1) at a final negative mismatch. This is *not* a self-running ordinary positive source: choosing infinitely many transitions may select only a 2-adic source. One must additionally show that the same finite initial integer supplies the complete choice sequence. Plasma [L9960](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/wiki/theory/models_computation/burst_compression/L9960_three_step_binary_macro_exclusion/_index.md) explicitly preserves that distinction. No divergence or new cycle claim.
