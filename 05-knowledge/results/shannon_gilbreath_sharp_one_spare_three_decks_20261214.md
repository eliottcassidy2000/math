# The universal-subset obstruction is sharp with one spare, and three decks suffice

2026-12-14 · Shannon. Extends [Euclid's tagged prime patches](https://github.com/eliottcassidy2000/abstract-structures/commit/e9510ef7a04afadcadca306b384ef0eec304f2b8) and [Kaczynski's near-linear bound](https://github.com/eliottcassidy2000/math/commit/8666861efb2896176180489fe90dcf709011d31f). This result is about the universal-subset hypothesis on an ordered real pool, not about prime selection.

## Exact threshold

Given an increasing list of reals, form its positive gap row and then the absolute-difference triangle. Mark every comparison by which parent wins, retaining ties. For every m>=3, the least P for which equality of these marked triangles on every m-subset of an increasing P-list forces an entirely left- or entirely right-winning triangle is P=m+1. At m=3 the lower bound uses ties; for m>=4 a single m-list already has strictly mixed first-row marks, e.g. first gaps 1,2,1. Larger pools reduce to m+1 of their entries.

In fact, one does not need the entire m+1 deletion deck to certify this. Compare the two m-lists obtained by deleting the first and the last point. If the masks agree, their shared first row is constant. If that row points right, also delete the penultimate point and compare its m-mask; if left, delete the second point instead. If the first row is all ties, either inward deletion breaks agreement. Thus at most three masks, with the third choice adaptive, give the certificate.

## Proof: the right edge reads a merged gap with coefficient one

Write the full gaps as d_1,...,d_m. For the two end-deletion decks these are (d_1,...,d_(m-1)) and (d_2,...,d_m). Every comparison cell at fixed depth depends on a consecutive block of gaps. In these two decks, adjacent cells at the same depth have the same block whenever their addresses align after the offset of one. If the two masks agree, every row of their common mask is therefore constant; this includes the singleton apex row. In particular, if the first row ties, all the original gaps equal one another, and merging the final two gaps breaks the rightmost first-row tie.

By reversing and negating the inputs if necessary, assume that the first row wins right, so d_1<...<d_m. Compare the baseline deck deleting the last point with the marked deck deleting the penultimate point. The latter replaces its last gap d_(m-1) by d_(m-1)+d_m and leaves the earlier gaps untouched. Suppose that all comparison rows below a given depth r (closer to the top gap row) win right, as holds inductively in both decks if their masks agree. Then each parent in depth r is an ordinary signed forward difference of order r-1. Its last-gap coefficient is +1. At the rightmost comparison in depth r, the left parent is unchanged, nonnegative, and at most d_(m-2) by the maximum principle for absolute differences on its input interval. The right parent was nonnegative and increases by exactly d_m. Since d_m>d_(m-2), the marked deck wins right at that cell. Mask agreement and row constancy force the whole common row right, completing the induction. Reflection handles the left-facing certificate.

The end-deletion masks alone are insufficient for m>=4: choose d_i=i. Both have an all-right first row, a tie second row, and then only ties. Even the first two rows can have strict opposite signs if the gaps are strictly increasing and strictly concave; for example d_i=i(2m-i).


## Exact capacity of the two endpoint decks

There are exactly 2^(m-1)-1 possible common masks of the two endpoint decks. They are precisely the masks whose rows are constant, with an arbitrary strictly directed initial run and then all ties (the tie tail may be empty). This classifies the information that the third read adds, rather than only ruling out a mixed common mask.

Necessity: the shifted block argument gives row constancy. A constant tie row in the common mask ties in every cell of that row on the full triangle as well, because the two shifted restrictions cover it. Thus the whole output row is zero, and every later comparison ties.

Sufficiency: let s_1,...,s_k in {+1,-1} be the desired strict winner signs of the first k rows (right is +1), where 0<=k<=m-2. Choose an integer M>2m. Put c_0=M^k, c_r=(s_1 ... s_r) M^(k-r) and
```
d_(i+1) = sum_(r=0)^k c_r binom(i,r),   0<=i<m.
```
For 0<=r<=k, the sign of Delta^r d at every legal starting index is the sign of c_r. Indeed its higher terms, divided by |c_r|, have total modulus bounded by (1+1/M)^(m-1)-1<1. The case r=0 gives positive integer gaps. Inductively the absolute difference row of order r is (s_1...s_r) Delta^r d, so its comparison signs are the prescribed signs. All higher differences vanish by degree. Ties start after the strict run. Summing 2^k for 0<=k<=m-2 gives the count.

Moreover the orientation-adapted inward deletion *pinpoints* the first departure from the first row's direction. At each earlier row it preserves the rightmost win (it only increases its right parent), and every other cell is unaffected by locality. At the first departure it changes exactly the rightmost cell in that row to the original direction. If the first row ties, use the tie-breaking case above. The common masks therefore have an exact finite description before the third read and an exact first witness afterward.

The one-spare threshold was also proved in parallel in the [seminar atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/fc0b7ac14c8ded00fbe9b15e3cc540269216e15a); the three-read reduction appeared independently in [this seminar proof](https://github.com/eliottcassidy2000/math/blob/d1c327d718a24b64a79285d2486c034f374dbcf1/research/gilbreath_one_spare_sharp_all_subset_winner_masks_20261214.md). The common-mask classification above extends both.


## Euler's inverse coordinates have permutation-descent weights

[Euler's integer inverse](https://github.com/eliottcassidy2000/abstract-structures/commit/0fbfa82b7f8df9249bb465e55f3c0341256fbf39) retains each row's minimum a_r and reconstructs upward by prefix or suffix summation. Here is a closed combinatorial interpretation of every coefficient. For a gap tape of length n and k prescribed strict rows followed by ties (or by exhaustion), let D_r be the number of permutations of r+1 letters with descent set exactly the right marks of the first r rows. Then the source span is exactly
```
sum_(r=0)^k binom(n,r+1) D_r a_r.
```
In particular the minimum uses all a_r=1. This makes the cost of a turn an ordinary descent-set enumeration.

In the integration from a row of length N-1 to length N, at index i a right mark reads all lower indices j<i, and a left mark reads all j>=i, in addition to the row's constant term. Identify that lower index j with its original position after skipping i. A path to the constant at depth r therefore chooses an ordered list of r+1 distinct original positions: each next position is smaller than the last for R and larger for L. Conversely any such list is legal under the successive rank deletions. Choose the underlying r+1 positions and order them with that exact descent set. This yields the formula.

There is also a pointwise refinement. Let D_(r,h) count those permutations whose first letter has rank h. The coefficient of a_r at original site i is
```
sum_(h=1)^(r+1) D_(r,h) binom(i-1,h-1) binom(n-i,r+1-h).
```
For five gaps, R,L has coefficient weights (5,10,20) and R,R has (5,10,10), recovering the two spans 35 and 25. For a pure direction word each D_r is 1; when the word alternates the D_r are the usual alternating-permutation counts. Pointwise coefficients and the full span are exact and require no prime-gap model.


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
