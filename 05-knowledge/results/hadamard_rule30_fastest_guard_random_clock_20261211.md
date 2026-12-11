# Rule 30 OR rim: exact fastest-edge guard and a uniform random-clock bound

The [exact renewal law](https://github.com/eliottcassidy2000/math/commit/0342252e2ecbe58daf24686b12c1e562b67931e1) determines whole-board return counts at fixed horizons through 128 and classifies their growth from the transfer graph. This is a different statement: a uniform bound when the horizon itself grows. It parallels the neighboring gate's guarded-run argument, but here the guards are observed at different times, not the initial bits of a single rail.

Use the one-sided right-rim map T with negative positions set to zero:

    (Tx)_i = x_i XOR (x_(i−1) OR x_(i−2)).

For a horizon P≥1 and reader i≥2P, the discrepancy (T^P x)_i XOR x_i depends only on x_(i−2P),...,x_(i−1). In fact (T^t x)_j = x_j XOR a function of lower bits, and the maximum backward speed is two sites per tick. Thus earlier exterior data and the reader bit never appear.

## The fastest signal with a hidden odd rail

Let j=i−2P, and compare two seeds differing only at j. After t ticks a difference cannot have traveled past j+2t. To travel one more fastest step, the other input of the OR gate must be zero. Hence the Boolean derivative with respect to x_j factors exactly as

    Δ_j[(T^P x)_i XOR x_i] = ∏_(t=0)^(P−1) [1 XOR (T^t x)_(j+2t+1)].

These are not arbitrary dependent events: guard t is x_(j+2t+1) XOR a function of bits j+1 through j+2t. It never reads x_j, since its backward cone stops at j+1. Once the P−1 interior even bits are chosen, there is exactly one vector of P odd bits for which all guards vanish, determined triangularly in increasing order. Thus exactly 2^(P−1) of the 2^(2P−1) contexts for the nonleading bits have nonzero derivative. For each of those contexts, exactly one of the two choices of x_j forces failure. This gives a constructive bank of 2^(P−1) disjoint forced-failure words of length 2P. Other words may also fail, so this is a lower bound on the full failure bank. The fastest-edge derivative proportion 2^(−P) is exact.

Equivalently the triangular guards replace the odd bits by the same number of independent coordinates. In a fair seed, the P guard values are independent fair bits, although they are read from overlapping space-time cones. This is precisely the information that direct sampling of the initial odd rail would lose.

## Consequences for long random boards, including Markov seeds

Write N for the number of bits in the prefix and h=floor((N−1)/(2P)). Place h disjoint length-2P windows, each with its reader immediately after it. Different readers can share a reader bit with the next window because that bit cancels from its own discrepancy. On independent fair bits,

    Pr(T^P returns on the whole prefix)
      ≤ (1−2^(−P−1))^h
      ≤ exp(−h·2^(−P−1)).

This holds for every P without a closed transfer census. In particular the fraction of length-N boards returning at any specified fixed P is exponentially small in N, even if a recurrent quotient component someday gives exponentially many returning words. There is a strict prefix entropy gap at every fixed horizon.

All finite-prefix periods are powers of two, by the triangular extension rule. Choose the largest dyadic P≤(1−ε)log₂N. For this P the upper bound tends to zero, indeed its exponent has magnitude at least a constant times N^ε/log N. Being a power of two, any period ≤(1−ε)log₂N would divide this P. Thus the period exceeds (1−ε)log₂N with probability tending to one. The same lower bound holds eventually almost surely along an infinite independent fair seed by summability of the error, for every fixed ε>0. The single all-zero-cone witness only gives the coefficient 1/2 in place of 1.

For independent biased bits or a positive-transition two-state Markov seed, condition on the past and the interior even locations of each window. For biased independent bits let δ=min(p,1−p). For Markov bits with all transitions at least η>0, let δ=η²/[η²+(1−η)²]. Each interior odd bit given its neighboring fixed even bits is a Markov bridge, and conditional on the intervening even bits the bridges are independent; a lone endpoint pinned on only one side still has conditional probability at least δ for either bit. Initially leave x_j unfixed: the first odd bit given the interior evens and the past is a mixture over x_j of such bridges, so it has the same lower bound. After applying the P guards, x_j given its right neighbor and the former past also has both values with probability at least δ (use stationarity for the initial window, or any initial law for windows starting after index zero). Requiring the unique prescribed value gives conditional failure probability at least δ^(P+1). Iterating over windows gives the same inequality with that substitute, quantifying the OR gate with dependent seeds without assuming independence of the guards.

## Exhaustive check of the derivative shortcut on small horizons

```js
for (let P=1;P<=7;P++) {
  const mask=(1<<(2*P+1))-1, target=1<<(2*P);
  const step=x=>x^(((x<<1)|(x<<2))&mask);
  let sensitive=0;
  const fail=x=>{let z=x;for(let t=0;t<P;t++)z=step(z);return !!((z^x)&target);};
  for(let x=0;x<(1<<(2*P));x+=2){
    let state=x, survives=1;
    for(let t=0;t<P;t++){survives&=1^((state>>(2*t+1))&1);state=step(state);}
    if((fail(x)^fail(x+1))!==survives) throw Error('maximal-speed derivative');
    sensitive+=survives;
  }
  if(sensitive!==2**(P-1)) throw Error('triangular count');
}
```
