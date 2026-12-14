# Dyadic difference tapes: cap six is still two clocks, but cap seven can exceed them

**Proved.** For every cyclic power-of-two period P≥4 and each of caps 4, 5, 6, the maximum time until the all-zero row is **2P−1**. The same top (4,2,1,0,…,0) attains it. There is an exact terminal-row criterion for attaining equality. At cap 7 the bound 2P−1 is no longer valid: the exact period-eight maximum is **18**, found by the exhaustive replay below. These are bounded cyclic Ducci tapes, not a certified frontier or a proof for prime gaps.

Inputs: the [extreme-ancestor top-color exclusion](https://github.com/eliottcassidy2000/math/blob/e9ebbe64cc6e27f7b91f08e998b179d37936bcac/research/gilbreath_arbitrary_cap_maximum_runs_truncated_mergers_20261214.md), the [cap-three clocks](https://github.com/eliottcassidy2000/math/blob/e1c8ad374a21efdf41c817b45c7050cb27050941/research/gilbreath_cap_three_gated_second_color_and_sharp_dyadic_lifetime_20261214.md), and the independent [cap-four and cap-five proof](https://github.com/eliottcassidy2000/math/blob/8d1c29b974925d50b7f35bba2750fbd2503699db/research/gilbreath_caps_four_five_sharp_dyadic_lifetime_20261214.md).

## A two-bit equality test at cap six

Parity is always the binary adjacent-XOR orbit. At the full-window row P−1 its value is the same bit c everywhere, because all Pascal coefficients of P−1 are odd. A pure extreme tape already dies by P. Otherwise row P−1 sees an intermediate top site in every cone, so it never takes the original maximum. If the original cap is at most six, the row has values at most five. Consequently its lift Y=(row−c)/2 takes values in {0,1,2}; from the next tick onward the original orbit is twice the orbit of Y. This works for an even as well as an odd original parity sum.

For any cap-two cyclic tape Y, if it contains an odd site, no maximum 2 survives at row P−1 by the same full-window exclusion. That row therefore equals its constant parity bit. It is nonzero iff the number of 1s in Y is odd. If Y is all even, it is twice a binary tape, and its P−1 row is nonzero iff the number of 2s is odd. Both cases die by P. Thus the original lifetime is exactly 2P−1 iff at row P−1 either

- the sum of its lifts Y is odd, or
- the lift is all even and its number of entries 2 is odd.

The cap-four witness gives a singleton 1 in the lifted row. To see the front explicitly, place (4,2,1) on the integer line with zeros elsewhere. At each tick its three ordered entries advance one place left (4, |4−2|, |2−1|), its right-hand trail stays binary, and the rightmost site 2 stays 1. Up to row P−3 the support fits inside the cycle without aliasing. At the next tick wrapping makes a 3 from that terminal 1 against the front 4; the next site contains 2, and the rest of the row is binary. Its parity is alternating, odd on even-indexed sites, since initially only site 2 is odd and the P−2 stencil consists of the even offsets. The 3 is at site 2 and the 2 at site 3. The next row has a single 3 at site 1 and 1 everywhere else. This also handles P=4. For P=2 every nonconstant tape dies in two steps regardless of cap.

For a general integer cap M, the full-window argument gives the recurrence L_M(P)≤max(P,P−1+L_floor((M−1)/2)(P)) for M≥2, where L is the maximum zero time. At cap seven one may improve it slightly: odd parity gives a cap-two lift at row P−1, and even parity gives a common parity already at P−2 and hence a cap-three lift. The general bound from this split is 3P−4 for P≥4; it need not be sharp. At P=8, for example, (7,0,7,1,6,3,0,0) dies at 18.

## Exact finite replay at period eight

The following memoized walk counts all 8^8 top tapes by their maximum entry, rather than assuming any special witness shape. Lifetime is cached one greater than the actual zero time, so that zero remains the marker for an uncomputed entry.

~~~js
const Z=1<<24, memo=new Uint8Array(Z);
memo[0]=1;
function step(v){
  let out=0;
  for(let i=0;i<24;i+=3)
    out|=Math.abs(((v>>>i)&7)-((i===21?v:v>>>(i+3))&7))<<i;
  return out;
}
function lifePlus(v){return memo[v]|| (memo[v]=1+lifePlus(step(v)));}
const max=Array(8).fill(0);
for(let v=1;v<Z;v++){
  let cap=0;
  for(let q=v;q;q>>>=3)cap=Math.max(cap,q&7);
  max[cap]=Math.max(max[cap],lifePlus(v)-1);
}
if(max.join(',')!=='0,8,8,14,15,15,15,18')throw Error(max);
~~~

The finite upper bound is about the cyclic integer model. Using this as a prime-gap argument would still require a valid cap, a compatible neighborhood of rows, and control of the nonperiodic boundaries.
