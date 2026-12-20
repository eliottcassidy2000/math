# Cross-window pairs save exactly one incidence at seven attempts

On the original lower-triangular 12-coordinate Pascal fixture with one silent lie and no rereads, the [two-window pooled optimum](https://github.com/eliottcassidy2000/math/blob/05cd9385fea5176c27c117868bddf46cc977c004/research/gauss-gilbreath-four-toggle-adaptive-pooled-noise.md#sharp-incidence-at-seven-attempts-thirteen) needs thirteen coordinate incidences in seven attempts. If the only change is to allow arbitrary-distance **pairs** (still no triples), the exact minimum falls to **twelve**. The [pair-only attempt bound](https://github.com/eliottcassidy2000/math/blob/1daa7d9cf3a75946e19fdb458b0665843b8cbb4a/research/euler-pascal-six-attempts-need-a-three-coordinate-pool.md) remains seven. The earlier transposed-Pascal ten-incidence tree is not used.

The tree below uses decimal masks in 1-based input coordinates (bit 0 reads coordinate 1). Internal nodes are [query, reference-match child, mismatch child]. Empty leaves accept only if their path has at most one mismatch, otherwise reject. In particular some actual branches pair coordinate 12 with one of 1,2,3,4,7,8; no larger fan-in occurs.
```js
const tree=[1,[3,[10,[2052,[12,[2048,[],[2049,[],[]]],[4,[2056,[],[]],[]]],[4,[2112,[2176,[],[]],[]],[]]],[4,[8,[2056,[2050,[],[]],[]],[]],[]]],[2,[2048,[8,[6,[5,[],[]],[]],[]],[]],[]]],[2,[3,[2048,[8,[4,[5,[],[]],[]],[]],[]],[]],[]]];
```

For the lower bound extend the linked pair-only replay by a remaining incidence argument w. Define each pool's cost as pop(m). In f use arguments (B,C,a,U,b,w), include w in the memo key, replace the stopping cutoff by `Math.min(b,w)<=a+(B?1:0)`, filter Q by cost≤w, and decrement w by the cost on both branches. The call `f(F,0n,1,0n,7,11)` fails; the call with w=12 succeeds. This search only uses the real lower-triangular orientation, because each answer mask was formed as a dot product with P(d)−P(d*) in F2.

An independent tree check is to generate the 300 worlds consisting of every bad d and the actual d*=2062, form their input differences by the same Pascal map, and trace each possible one-error placement including none. Enforce distinct queries per path, fan-in at most two, and terminal correctness. A worst path has twelve incidences and seven queries. This concerns the marked binary parity fixture, not a raw-prime-gap certificate.
