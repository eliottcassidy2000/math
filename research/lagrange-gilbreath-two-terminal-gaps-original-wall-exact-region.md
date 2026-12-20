# Exact two-gap safety region for the original prime-2 wall

Fix the actual primes through **80,420,113**, including 2, then append two synthetic odd endpoints with positive half-gaps x,y. Set M=2,345,738 and let T(x) be the total charge of the inner right diagonal obtained by appending just x to the normalized odd-prime half-gap tape. Every positive-depth entry of the **original leftmost column** is 1 through the two-append apex **if and only if**
```
1 ≤ x ≤ 2,345,739,       1 ≤ y ≤ T(x)+1.
```
There is no parity restriction inside this exact region. Its unique maximal origin-anchored rectangle has caps **(2,345,739, 2,345,766)**. The whole region contains **4,302,932,574,802,227,944** synthetic pairs, of which the common rectangle contains 5,502,554,791,074.

## Two deadlines, not just the final output

In [Shannon’s original-wall recurrence](https://github.com/eliottcassidy2000/math/blob/fefdf10d46b53e5f2164c14a1acc39a8fad03303/research/shannon-gilbreath-264-terminal-gaps-original-left-wall.md), the verified integer collar and binary old tape make all old wall entries 1. When a new normalized left edge H is read while the old original wall entry is 1, the next original entry is |2H−1|, so it is 1 exactly when H is 0 or 1.

The two new deadlines are successive depths in the normalized tape. At the first, the left cell is the one-append apex B(x)=max(x−M,(x−M) mod 2), from the [two-terminal parity-envelope replay](https://github.com/eliottcassidy2000/math/blob/c5cd0587f64907d9b6da8b3ed11b4d317fa968f9/research/lagrange-gilbreath-full-apex-two-gap-sharp-parity-envelope.md). This is binary iff x≤M+1. At the second deadline, for that same range of x, both of [Littlewood's joint parity envelopes](https://github.com/eliottcassidy2000/math/blob/88f47a3cfb9e9809be760ca99427039eebc3853c/research/littlewood-gilbreath-full-apex-two-gap-exact-envelope.md#the-companion-zero-cutoff-and-all-late-depths) apply: the odd y through T(x) give 0, and the even y through T(x)+1 give 1 (T is odd). For y≥T(x)+2 every fold takes its unreflected branch and the output is y−T(x)≥2. This proves necessity and sufficiency. Since T is minimized at x=1 with T(1)=2,345,765, the rectangle is sharp, with failures on both adjacent outer edges.

In particular (x,y)=(2,345,740,2) is **not** wall-safe, despite its normalized apex being 1. The one-append apex is 2, so the original wall goes to 3 at the first new deadline and returns to 1 at the next. This is an explicit false positive for a test that observes only the final apex; the [unread-penultimate final-apex theorem](https://github.com/eliottcassidy2000/math/blob/e15b9fd58dea445f6dcc6b21a9804e3d5da74011/research/cauchy-gilbreath-full-apex-unbounded-unread-penultimate-parity.md) correctly does not certify the path to it. At (1,2,345,767) it is instead the second new deadline that fails.

## Exact count

At each x in the indicated range there are T(x)+1 choices, exactly twice the even-fiber count. The pinned Pascal replay already counted 2,151,469,038,811,967,220 even choices across x=1,…,M+2, with T(M+2)=5,502,821,706,495. Remove that last slice and double:
```js
const denseEven=2151469038811967220n, lastCharge=5502821706495n;
if(2n*denseEven-(lastCharge+1n)!==4302932574802227944n)throw Error("region");
if(2345739n*2345766n!==5502554791074n)throw Error("rectangle");
```

This is an exact finite extension region with fixed ancestry. It does not assert that the appended endpoints are prime or that arbitrary real prime-gap tails stay safe.
