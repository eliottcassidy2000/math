# One deleted tensor cell gives a two-pulse Gilbreath trace

This extends the [five-site unequal-shore calculation](https://github.com/eliottcassidy2000/math/blob/d213fa931996a79930d81828118a647732b6a8a1/research/euler-gilbreath-unequal-shores-full-grid-and-five-site-defects.md) using the [signed mixed-direction register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md). The distinction is between a deleted tensor cell, its projected index, and the choice of which occurrence to keep at a collision.

## All widths

Let k≥3, n=2k−1. Two affine descriptions with unequal slopes use k old shore levels and two new ones, all used, over n successive indices. Orient and scale by the slope difference so that the full board projects to A and A+d, d>0, and the chosen old level at i is b_i=i−d c_i, c_i∈{0,1}. Normalize the lattice unit of the chosen old levels by their gcd of differences. In this unit form R_i=|b_{i+2}−2b_{i+1}+b_i|; its absolute difference is the literal binary-boundary test. On an increasing raw affine tape this is the third absolute-difference row, expressed in the residual unit.

**Theorem.** If the normalized third row is binary and nonzero, then d=1. There are exactly n−1 marked nonzero old-level words up to translation in this orientation. Their curvature is 2 except on the two cells touching a unique zero increment of c (where it is 1); at a boundary only one of these cells is present. For the zero increment at gap index h∈[0,n−2], the third-row support is exactly {h−2,h} intersected with [0,n−4]. Distinct marked words can give the same output at the boundary.

### Proof

Since there are exactly 2k cells and 2k−1 indices, restore the unselected cell and let j be its projected index. The complete coefficient ledger is the Laurent polynomial
```
(1+z^d) Σ_{a∈A} z^a = Σ_{i=0}^{n−1} z^i + z^j.
```
This is the pushforward of the product of the two shore indicators, with the deleted cell carried as a separate mark. The complete column forces all differences of A to be integral after normalization. Since the other column contributes some cells as well, d is integral. At least k−1 levels are selected in both columns, so d≤n−1.

If j≥0, the first d selected entries must use the untranslated column: A has no negative element, so A+d does not meet those entries. If j<0, no index lies beyond n−1, so the last d selected entries must use the translated column instead. Thus for d≥2 the gcd is one, since consecutive entries in that block differ by one. Every curvature is a multiple of d, so binary third row forces the curvature to be constant and the output to be zero. In fact d≥3 cannot give binary at all: that block forces one curvature zero, hence all zero, making c affine and therefore constant, contrary to both columns being used.

For d=1, evaluating the ledger at z=−1 gives j odd. If j is outside the observed interval it must be −1 or n (all A levels are observed and the shift is 1). The columns then alternate and the third row is zero. Otherwise j ranges over 1,3,…,n−2. Compare coefficients from the left: a_i+a_{i−1}=1 except at j, where it is 2 and both columns are present. This uniquely determines the full indicator. Choosing either occurrence at j makes c alternate except for one equality, at h=j−1 or h=j respectively. These give each h exactly once. The first differences of c are 0 at h and alternate ±1 elsewhere. The second differences therefore have magnitudes 2 except at the two neighbors of the zero increment, giving the stated trace. The lattice unit is one, since at that increment b increases by one.

## Actual consecutive primes and an all-width conditional construction

All six seven-site marked defects occur on consecutive primes with unit residual scale. Indexed by h, their starting primes are 114743, 1549, 739, 53, 8669, 2735119. For example h=3 has (53,59,61,67,71,73,79), half-gaps (3,1,3,2,1,3), and third row (0,1,0,1) in half-gap units. No nine-site unit defect occurs among primes through 20,000,000 in the replay below. This is a finite census, not an impossibility claim.

Every h at every width is realizable conditionally on Dickson's prime-tuples conjecture, with **scale one**, not just up to dilation. Take the specified c and choose a drift M≥2 divisible by all primes ≤n. The offsets e_i=2(Mi−c_i+c_0) are strictly increasing, and modulo each odd prime ≤n they hit at most two residues; modulo 2 they all agree. Larger primes cannot be covered by n offsets. For each missing even offset between the endpoints, choose a distinct odd guard prime larger than the whole span and impose that the translate of the missing offset is zero modulo its guard. Each guard leaves every designated offset nonzero. By CRT (also taking the base odd), the resulting n linear forms are admissible: primes dividing the progression modulus never divide any designated form, and the rest inherit the original offset test. Dickson supplies arbitrarily large base values where the designated offsets are prime and all omitted candidates are composite. This constructs the two affine carriers and literal third row, not the leading Gilbreath wall.

### Finite replay (JavaScript)

```js
const N=20000000,S=new Uint8Array(N+1),P=[];
for(let p=2;p<=N;p++) if(!S[p]) {
  P.push(p);
  if(p*p<=N) for(let j=p*p;j<=N;j+=p) S[j]=1;
}
const G=P.slice(2).map((p,i)=>(p-P[i+1])/2), hit={};
for(let i=0;i+3<G.length;i++) for(let M=G[i]-1;M<=G[i]+1;M++){
  if(M<2) continue;
  let last=0,h=-1;
  for(let t=0;i+t<G.length;t++){
    const x=G[i+t]-M;
    if(Math.abs(x)>1||(!x&&h>=0)||(x&&x===last)) break;
    if(!x) h=t; else last=x;
    const n=t+2;
    if(n>=5&&n%2&&h>=0) hit[n+":"+h]??=P.slice(i+1,i+1+n);
  }
}
if(Object.keys(hit).length!==10) throw Error("census");
if([0,1,2,3,4,5].some((h)=>hit["7:"+h][0] !==
  [114743,1549,739,53,8669,2735119][h])) throw Error("witness");
```
