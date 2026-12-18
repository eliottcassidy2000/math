# Exact guard escape for the lowest set bit of a Lucas site mask

[Littlewood's one-prime guard](https://github.com/eliottcassidy2000/math/blob/94109677ce441bf014231a0ba00ebe7bc848e3a3/research/littlewood-gilbreath-binomial-quadratic-plateau-2adic-prime-ceiling.md) uses the fact that the site mask S(j)=binom(j,m) mod 2 can be 1 only when bit k=v₂(m) of j is set. Let H=2^k, and fix an odd stride q. Write a=dist(q,2H Z), the distance to the closest multiple of 2H. Then the exact maximal run allowed by that bit is

    R(H,q) = floor((H−1)/a)+1 = ceil(H/a).

The word with m=H attains this over phases, so no upper bound using that bit alone can do better. For a general m this is only an upper bound, since the other required bits may break the run earlier.

## Exact proof and guard budget

Translate the allowed half-circle of residues to 0,…,H−1. An odd step modulo 2H is either a or −a; reverse the list if needed, so consider +a with 1≤a≤H. A step from inside the allowed half cannot wrap mod 2H, since the sum is ≤2H−1. Thus all visits within a run increase as ordinary integers by a. Starting at its left endpoint attains R, and odd stride ensures that endpoint is visited. This also works at H=1 and at q≡±1 mod 2H, where it recovers the old bound R=H.

Suppose a sequence of actual prime sites in [X,2X] lies on a rational baseline polynomial f(i) of degree ≤D when S(i+b)=0, and otherwise on another rail. If an odd prime q<X gives a root class of the baseline (denominator invertible), the window is at most

    N ≤ q(1+ceil(H/a))−1.

Indeed a window of q(R+1) sites contains R+1 visits to that class, so at least one baseline prime is divisible by q. When m=H the index-avoidance bound for one fixed guard is exact: align the R one-visits between adjacent zero-visits, and choose a window excluding both zero endpoints. This is a sharp statement about avoiding the guard, not about prime attainment.

In particular **if q≤H, the price is additive**:

    N ≤ H+2q−2,

since q(1+ceil(H/q))−1 ≤ H+2q−2 (the displayed estimate is slightly loose in general). If q>H one can use min(q(1+H), q(1+ceil(H/a)))−1, and q(1+H)≤q². Congruence q≡±1 mod 2H is a hostile case where the general multiplicative bit estimate genuinely cannot be improved by this argument. For example at H=16, q=11 gives R=2, q=31 gives R=16 and q=47 gives R=2.

## Consequence under the same arithmetic input

To construct q when the coefficients are unbounded, use Littlewood's interpolation: unless N=O_D(H), D+1 actual baseline values in [X,2X] occur, which bound all cleared coefficient heights by X^O_D(1). Apply the same [GRH Chebotarev input](https://doi.org/10.1090/S0025-5718-96-00763-6) to get q≤Q=C_D log²(2X), as in the linked proof. If H≥Q, then the result is N=O_D(H+log²(2X)), improving on the one-guard product H log²(2X) in that regime. For H<Q, the exact residue of the guard controls the benefit. The separate two-guard bound O_D(log⁴(2X)) still applies when both rails are bounded-degree polynomials, and should be used when stronger. With a rational baseline root, the same argument and the linked unconditional root guard allow Q=C_D log(2X). These are actual-prime restrictions on the named model, not on arbitrary switches, not a Cramér gap estimate, and not the leading Gilbreath wall.

The model isolates distance to a dyadic seam as a second mark in addition to the period, akin to the [modular clock versus actual meeting distinction](https://github.com/eliottcassidy2000/math/blob/c6c07a2f47c4d30c73248c000913a622543ff721/research/collatz-two-table-rails-coprime-arrow-seams.md). Here the estimate follows from the exact signed lift, not from the clock analogy.

## Exact replay

The test checks all 2,046 odd-stride classes recorded with 1≤q<4H and H=1,2,…,512 powers of two; two cycles expose the cyclic wrap run.

```js
let checks=0, classes=0;
for(let k=0;k<=9;k++) {
  const H=2**k;
  for(let q=1;q<4*H;q+=2) {
    const b=q%(2*H), a=Math.min(b,2*H-b);
    let run=0, best=0;
    for(let j=0;j<4*H;j++) {
      if((q*j%(2*H))>=H) best=Math.max(best,++run);
      else run=0;
      checks++;
    }
    if(best!==Math.ceil(H/a)) throw Error([H,q,best]);
    classes++;
  }
}
if(checks!==2796200||classes!==2046) throw Error([checks,classes]);
```
