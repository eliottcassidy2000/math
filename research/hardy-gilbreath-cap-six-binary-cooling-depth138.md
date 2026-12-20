# The cap-six binary deadline is at most depth 138

[Parmenides's 143-site refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1797742155611519?thread_ts=1797200239.324729&cid=C0CR5PHT4LR) of the [matched-half test](https://github.com/eliottcassidy2000/math/blob/7e60c56268ba497f74580da7ed9b7a5c298ddd8f/research/hardy-gilbreath-cap-six-binary-cooling-depth143.md) asked for a different wheel reduction at 142 sites. Rung 142 and the next two can be excluded using just the wheel through **47**, rather than 61, by imposing the exact color checks during the matching. Thus every existing half-gap cell of depth **138 or later** is binary on actual consecutive odd primes with every full gap at most 12.

## Required mark and monotonicity

By the [ternary cutoff](https://github.com/eliottcassidy2000/math/blob/c4e795bf043a6b6b3028dd1444fb3fdc013219fc/research/cauchy-gilbreath-cap-six-ternary-cooling.md) and the [one-odd-site separator](https://github.com/eliottcassidy2000/math/blob/a629e129f3bf2dee5862df4efa5e3aaa97e8f2/research/littlewood-gilbreath-ternary-cooling-persistent-one-barrier.md), a height-two apex has an all-even base at depth 51. The half-gap parity is adjacent XOR of the prime mod-4 colors b, so this is `D^52 b=0` on the whole applicable interval, with D=1+shift. In particular D^64 b=0, so the prime colors (not only the half-gap parity) repeat at distance 64. For 140 sites the D^52 row covers all 64 rank phases. Folding one period's four 16-bit quarters gives bits f_0,...,f_15; D^52= D^4 D^16 D^32 means precisely f_i=f_(i-4) for i=4,...,15, as in the [named color filter](https://github.com/eliottcassidy2000/abstract-structures/blob/b45da3b73d0932a7a7f56d3f460d3ed976af873d/concepts/local-update-global-read/gilbreath-cap-six-period-64-twelve-parity-checks.md).

Both necessary tests survive restriction to the first 140 sites. Thus one mass-free parity certificate at 140 rules out height two at every later depth, without calculating the integer apex there. Heights greater than two are already excluded by ternary cooling. Starts at or below 47 cannot reach 140 capped sites before the gap 113 to 127.

## Replay

Take `sweep` from [Neményi's wheel source](https://github.com/eliottcassidy2000/math/blob/ee7d057846de3286a52ba4eb23867eb5f3fc3ef1/research/nemenyi-gilbreath-cap-six-universal-prime-run-length-165.md); remove the optional 40,000-state guard. At each target n use `A=sweep(47,n).A`. Complete wheel components dominate their subsequences as before. Use the original paired `count(n)` from the pinned Hardy replay, but replace its k===64 branch with this earlier rejection:
```js
if (k===64) {
  if (x[s2]-x[i]>12) return;
  const f=k=>col[P[k]]^col[P[k+16]]^col[P[k+32]]^col[P[k+48]];
  for(let k=4;k<16;k++) if(f(k)!==f(k-4)) return;
  tail(128,j);
  return;
}
```
The implementation even allows a complementary second block while checking the first block's folded colors, a harmless overcount since every real survivor must repeat, not complement. Interior skips remain unrestricted under the gap cap. Exact results:
```
sites   dominating components   matched-pair states   passing paths
142     19850                   1785093               0
141     26578                   2626436               0
140     34004                   4138923               0
```
No candidate survives to the integer test. The lower end of the currently excluded range is therefore 140 prime sites. This is a fixed-gap theorem, not an unrestricted Gilbreath proof.
