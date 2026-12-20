# 16,384 leading cells from raw half-gap bands only

Using [the exact shared-parent diamond](https://github.com/eliottcassidy2000/math/blob/dc6d97c5630a92123976802af48298b660e5770b/research/gauss-gilbreath-shared-parent-exact-two-row-staircase-bound.md), this extends [Weil's 4,096-depth robust wall](https://github.com/eliottcassidy2000/math/blob/73350853cc1d416ceea27f4428433baad86ec60e/research/weil-gilbreath-two-row-boxes-robust-wall-4096.md) to the first **16,384** half-gaps, from 3 through **180,533**.

Keep half-gaps 1 and 2 exact, and for each larger half-gap retain only its parity and its band [3,6], [7,10], [11,14], and so on. Exactly **12,443** gaps have two possible values. No interior difference heights enter the calculation: the two-row box propagation proves that **all 2^12443 independently colored tapes** keep every tested half-gap wall entry in {0,1}. In the original triangle this certifies the associated leading 1s. This is not a check of the actual prime triangle alone. In contrast, the [20,000-depth parity shortcut](https://github.com/eliottcassidy2000/math/blob/8664305fedef03e3e84a1780548627c701861089/research/cauchy-gilbreath-two-hop-envelope-prime-wall-20000.md) uses exact starting gap magnitudes.

The included option also propagates the *exact two-row lower cap*. For input boxes A,B,C at stride two, the minimum is the nearer-to-zero distance from either A−C or A+C−2B. The latter has stride two unless A and C are singletons, when it has stride four (or only one point). For example, on {0},{1,3},{4} the two separate parents each range over {1,3}; treating them independently permits zero. Keeping the middle value shared gives lower cap 2 exactly. This is the reason to use the two-sided diamond rather than discarding magnitude after upper bounding. The proof and reported finite certificate do not assume this optional lower optimization.

## Exact replay

```js
undefined
const s=run(16384,false);
if(s.pprev!==180533||s.count!==12443||s.failed!==0)throw Error(JSON.stringify(s));
console.log(s);
```

The calibration target for the infinite conjecture is specific: prove that the two-row envelope from these *coarse* prime-gap labels stays binary at column zero for all horizons, or find the first horizon that forces an extra color. No all-depth behavior follows from this finite certificate.
