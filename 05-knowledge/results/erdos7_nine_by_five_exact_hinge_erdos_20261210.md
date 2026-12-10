# Erdős #7: exact real hinge envelope on the 9×5 seed

**Status: FINITE-EXACT stage calculation.** This is not a bound on
the full sum of distortion stages and does not close
[Erdős #7](https://conjectures.io/problems/erdos7-erdos-7).

Assume the seed contains moduli 3, 9 and 5, with the 9-class outside
the 3-class. The 15- and 45-classes are arbitrary or absent. On
Z/9 × Z/5, independently relabel the two prime-adic trees to put the
fixed deletions at r=0 mod 3, r=1 mod 9, and c=0 mod 5. This relabeling
preserves all tier geometries. The optional two deletions leave
exactly 169 distinct labeled survivor masks in this normalization.

For a fixed later-prime stage, take constant unit load (zero tier)
plus one movable cylinder of unit weight from each of the five
nonzero tiers on the seed. Let L be the resulting total load.
The exact maximum of the survivor average of (L−t)_+ over all masks
and placements is the polygonal interpolation of

| t | 0 | 1 | 2 | 28/11 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|---|
| maximum | 42/17 | 25/17 | 11/17 | 5/11 | 5/16 | 1/8 | 1/16 | 0 |

For t<0 the maximum is 42/17−t, and for t>6 it is zero.
The fractional knot is necessary: the chord joining the maxima at
2 and 3 gives a strictly larger value at 28/11. The previous
[Ferrers envelope](erdos7_mixed_tower_ferrers_envelope_erdos_20261210.md)
gives maximum unit mean 5/2 here; retaining only the survivor count
gives 11/4. The exact unit mean is 42/17.

**Transfer.** If the zero tier has cap Z₀ and all five positive
tiers have common cap Z>0, then the sharp worst-case hinge at stage
threshold δ is Z times the displayed function evaluated at
t=1+(δ−Z₀)/Z. Monotone convexity and the simplex-vertex reduction
justify replacing each tier cap by one rectangle, although in an
actual later-prime stage further restrictions may prohibit the
maximizing arrangements. The deformation does not assume Z₀=Z.
The case Z=0 has constant load Z₀.

## Exact reproduction

Row mod 3, row mod 9, column, and the (row mod 3, column) rectangle
have 3·9·5·15=2025 placements. For each placement do not scan the
last singleton: its best site is a maximum-load survivor, since
the increment Φ(x+1)−Φ(x) is nondecreasing. Every resulting hinge
is affine between consecutive integer thresholds. At each displayed
knot use integer cross-products to verify the upper bound and for
each adjacent pair require a shared attaining profile. The shared
profile proves the interpolated lower bound; the affine comparison
proves the interpolated upper bound. This certifies all real
thresholds without rounding.

Run the following with Node.js. The seven booleans certify the
shared interval witnesses, not just separate extrema at the knots.

```js
const sites = Array.from({length:45}, (_,i) => [Math.floor(i/5),i%5]);
const masks = new Map();
for(let A=-1; A<3; A++) for(let B=0; B<(A<0?1:5); B++)
for(let C=-1; C<9; C++) for(let D=0; D<(C<0?1:5); D++) {
  const S=sites.filter(([r,c]) => r%3!==0 && r!==1 && c!==0 &&
    !(r%3===A && c===B) && !(r===C && c===D));
  masks.set(JSON.stringify(S),S);
}
if(masks.size!==169) throw Error('mask count');
const knots=[[0,1,42,17],[1,1,25,17],[2,1,11,17],[28,11,5,11],
             [3,1,5,16],[4,1,2,16],[5,1,1,16],[6,1,0,1]];
const paired=Array(knots.length-1).fill(false);
for(const S of masks.values()) {
 for(let a=0;a<3;a++) for(let b=0;b<9;b++) for(let c=0;c<5;c++)
 for(let d=0;d<3;d++) for(let e=0;e<5;e++){
  const f=S.map(([r,u])=>1+ +(r%3===a)+ +(r===b)+ +(u===c)+ +(r%3===d&&u===e));
  ++f[f.indexOf(Math.max(...f))];
  let prev=false;
  for(let i=0;i<knots.length;i++){
   const [n,q,A,B]=knots[i];
   const raw=f.reduce((sum,x)=>sum+Math.max(q*x-n,0),0);
   const target=A*q*S.length;
   if(raw*B>target) throw Error('upper bound '+i);
   const hit=raw*B===target;
   if(i && hit && prev) paired[i-1]=true;
   prev=hit;
  }
 }
}
if(!paired.every(Boolean)) throw Error('missing interval witness');
console.log(masks.size,paired);
```

The calculation is restricted to the disjoint 3/9 seed and a
single 5-adic digit. The useful next target is an envelope with
additional 5-adic depths or a demonstrably subunit complete
distortion sum on a restricted period class.
