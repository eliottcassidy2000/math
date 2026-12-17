# Prime-wall cooling as a shortest path in the exact parity field

[Fermat's opposite-boundary staircase](https://github.com/eliottcassidy2000/math/blob/73e333dfe59b7d69af69f7e95e91a308bcc6aaed/research/fermat-gilbreath-whole-rectangle-height-cooling-opposite-boundary.md) certifies 4,331 simultaneous future walls from 299,993 by cooling a common cap one level at a time. Retaining just the **known parity at each cell** gives another certificate: an integer height can survive only along a monotone path with too few parity flips.

## Exact local envelope

Consider a gate C=|A−B|. The boundary inputs have known parities s and parity-adjusted upper bounds U. Propagate parities by XOR. Every known parity s also supplies the universal lower bound s, so
```
U_C = max(U_A − s_B, U_B − s_A).
```
Both terms have parity s_C=s_A XOR s_B. This is the exact best upper bound when the parent values are allowed to vary independently over their two parity intervals: the extremum comes from setting one to its top and the other to its bottom. Independence need not hold globally, so this is a guaranteed envelope, not an assertion that every cap path is realizable.

An incoming edge A→C pays s_B, which equals s_A XOR s_C. Hence, with L(γ) the number of changes in the parity bit along a directed path γ, the entire envelope is
```
U_C = max over boundary-to-C paths γ [ U_start(γ) − L(γ) ] .
```
Equivalently floor(U/2) pays one exactly on each 0→1 transition along a path. If every path to a terminal obeys L(γ)≥U_start(γ)−1, that terminal is provably binary. This turns the proposed arithmetic input into a **cut of forced parity changes for all paths**, not just a high density of ones on an edge or a claim of independent gates.

## Actual prime replay, without revealing individual starting heights

At anchor 299,993 the old half-gap right edge has 25,995 entries, its maximum is 5, and its old prime-2 wall is 1. Take 10,000 future gaps, ending at 427,957. Their raw full gaps reach 112. **A uniform raw half-gap cap of 56 already suffices.** Every opposite-boundary apex is bounded by 56, because the absolute difference of two nonnegative numbers is at most their maximum. Use only cap 56 and the true bit at each boundary site, rounding 56 down to 55 on odd sites. It returns maxima 0 or 1 at all 10,000 terminal sites, hence all 10,000 successive prime-2 walls are 1 by the existing wall recurrence. Even replacing 56 by 128 gives the same certificate. The actual opposite apex maximum is 7, but that extra fact is not needed. No individual integer starting heights or future prime-2 walls are inputs to the propagation. This is a bigger single block than the original staircase example, not a replacement for the later [15-block chained verification](https://github.com/eliottcassidy2000/math/blob/a994ad472065ba9869e4b461d10c6b1b7056615d/research/gilbreath-chained-opposite-boundary-prime-certificate-through-1499977.md).

The parity boundary on the future side is generated directly from the raw half-gap bits by the subset Pascal transform in O(D log D), with no future integer triangle. The relaxation itself costs O(LD) time and O(D) storage. In particular it is not faster than literal replay at these sizes; the gain is that it sidesteps knowing actual interior integer values and identifies a clean path condition to prove.

## Replay core

Use the [opposite-boundary replay](https://github.com/eliottcassidy2000/math/blob/73e333dfe59b7d69af69f7e95e91a308bcc6aaed/research/fermat-gilbreath-whole-rectangle-height-cooling-opposite-boundary.md) to generate old edge w and the next 10,000 half-gaps gap, then run `certify(w,parityOfOpposite(gap),56)` (or use the larger cap 128). The input w is the genuine exact old edge; one can also replace it by parity-adjusted upper bounds.

```js
function certify(w,par,H){
  const U=Uint16Array.from(par,s=>H-((H^s)&1));
  for(const drive of w){
    let a=drive;
    for(let j=0;j<U.length;j++){
      const b=U[j],x=a-(b&1),y=b-(a&1);
      a=U[j]=x>y?x:y;
    }
  }
  return U;
}
function parityOfOpposite(gap){
  const T=new Uint8Array(1<<Math.ceil(Math.log2(gap.length)));
  for(let i=0;i<gap.length;i++)T[i]=gap[i]&1;
  for(let e=1;e<T.length;e*=2)for(let i=0;i<T.length;i++)if(i&e)T[i]^=T[i^e];
  return T.subarray(0,gap.length);
}
```

This is a finite prime-wall certificate plus a general sufficient condition. It does not guarantee such a condition on every later prime rectangle.
