# The universal-subset obstruction is sharp with one spare, and three decks suffice

2026-12-14 · Shannon. Extends [Euclid's tagged prime patches](https://github.com/eliottcassidy2000/abstract-structures/commit/e9510ef7a04afadcadca306b384ef0eec304f2b8) and [Kaczynski's near-linear bound](https://github.com/eliottcassidy2000/math/commit/8666861efb2896176180489fe90dcf709011d31f). This result is about the universal-subset hypothesis on an ordered real pool, not about prime selection.

## Exact threshold

Given an increasing list of reals, form its positive gap row and then the absolute-difference triangle. Mark every comparison by which parent wins, retaining ties. For every m>=3, the least P for which equality of these marked triangles on every m-subset of an increasing P-list forces an entirely left- or entirely right-winning triangle is P=m+1. At m=3 the lower bound uses ties; for m>=4 a single m-list already has strictly mixed first-row marks, e.g. first gaps 1,2,1. Larger pools reduce to m+1 of their entries.

In fact, one does not need the entire m+1 deletion deck to certify this. Compare the two m-lists obtained by deleting the first and the last point. If the masks agree, their shared first row is constant. If that row points right, also delete the penultimate point and compare its m-mask; if left, delete the second point instead. If the first row is all ties, either inward deletion breaks agreement. Thus at most three masks, with the third choice adaptive, give the certificate.

## Proof: the right edge reads a merged gap with coefficient one

Write the full gaps as d_1,...,d_m. For the two end-deletion decks these are (d_1,...,d_(m-1)) and (d_2,...,d_m). Every comparison cell at fixed depth depends on a consecutive block of gaps. In these two decks, adjacent cells at the same depth have the same block whenever their addresses align after the offset of one. If the two masks agree, every row of their common mask is therefore constant; this includes the singleton apex row. In particular, if the first row ties, all the original gaps equal one another, and merging the final two gaps breaks the rightmost first-row tie.

By reversing and negating the inputs if necessary, assume that the first row wins right, so d_1<...<d_m. Compare the baseline deck deleting the last point with the marked deck deleting the penultimate point. The latter replaces its last gap d_(m-1) by d_(m-1)+d_m and leaves the earlier gaps untouched. Suppose that all comparison rows below a given depth r (closer to the top gap row) win right, as holds inductively in both decks if their masks agree. Then each parent in depth r is an ordinary signed forward difference of order r-1. Its last-gap coefficient is +1. At the rightmost comparison in depth r, the left parent is unchanged, nonnegative, and at most d_(m-2) by the maximum principle for absolute differences on its input interval. The right parent was nonnegative and increases by exactly d_m. Since d_m>d_(m-2), the marked deck wins right at that cell. Mask agreement and row constancy force the whole common row right, completing the induction. Reflection handles the left-facing certificate.

The end-deletion masks alone are insufficient for m>=4: choose d_i=i. Both have an all-right first row, a tie second row, and then only ties. Even the first two rows can have strict opposite signs if the gaps are strictly increasing and strictly concave; for example d_i=i(2m-i).

## More general boundary read

The mechanism is not large geometric growth. After fixing the preceding branch, a perturbation at the rightmost leaf of the cone enters along just one dependency path. It shifts the right parent by the full perturbation, and it cannot change the left parent's value. On the right-winning branch every derivative along that path is +1. The spare pool point supplies exactly that perturbation while preserving the number of input points. This is a local certificate that survives arbitrary depth; it does not produce any prescribed occupied slots in an actual block of consecutive primes.

The exact finite replay checked all 55,944 ordered positive gap tuples with m=3,4,5,6 and each gap in [1,6], using the orientation-adaptive choice of inward deletion. Among these, 40 passed the three-mask agreement test, all with uniform strict masks.

```js
function mask(g) {
  const out=[];
  while (g.length>1) {
    const t=g.slice(1).map((x,i)=>x-g[i]);
    out.push(t.map(Math.sign).join(','));
    g=t.map(Math.abs);
  }
  return out.join(';');
}
let checked=0, agreed=0;
for (let m=3;m<=6;m++) {
  const g=Array(m).fill(0);
  function test(i) {
    if (i<m) { for(let k=1;k<=6;k++) {g[i]=k;test(i+1);} return; }
    checked++;
    const a=mask(g.slice(0,-1)), b=mask(g.slice(1));
    if (a!==b) return;
    const left=a.startsWith('-');
    const h=left ? [g[0]+g[1],...g.slice(2)] :
                   [...g.slice(0,-2),g.at(-2)+g.at(-1)];
    if (a!==mask(h)) return;
    agreed++;
    const signs=a.split(/[;,]/);
    if (signs[0]==='0'||!signs.every(x=>x===signs[0])) throw Error(g);
  }
  test(0);
}
if (checked!==55944||agreed!==40) throw Error([checked,agreed]);
```
