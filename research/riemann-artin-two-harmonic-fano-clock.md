# A seven-phase clock shortens the two-harmonic window

For the [named spectrum {0,δ,2δ}](https://github.com/eliottcassidy2000/math/blob/ac841f5b1dc8ef44fe0d0da7b7a446948b88e274/research/riemann-artin-named-harmonics-shared-clock-exact-obstruction.md), exact shared-clock cancellation is possible with horizon δN=18π/7, strictly below the independent optimum 8π/3. This saves exactly 2π/21 in gap units. The construction uses a Fano difference set and its reflected translate. It does not give the optimal correlated horizon.

## The clock

Set h=2π/(7δ). The nonnegative barycentric times (X,Y,N−X−Y) are h times a randomly permuted triple:
     
    (0,4,5)   with probability 3/7
    (1,2,6)   with probability 3/7
    (3,3,3)   with probability 1/7.

Each triple sums to 9. The first two rows each have six equally likely permutations, so the joint X,Y law has 13 addresses on one addition mesh. A single port takes all seven residues 0,...,6 with equal probability: each value in a nonconstant triple occurs with conditional probability 1/3 and the remaining value is the constant 3. Hence its first and second harmonic both vanish.

For two distinct ports the directed difference modulo 7 is also exactly uniform. Both nonconstant triples are cyclic (7,3,1) difference sets: each of their six ordered differences hits one distinct nonzero residue. Indeed {0,4,5} has differences ±1,±2,±3, and {1,2,6}=6−{0,4,5} modulo 7 has the same property. The constant row supplies exactly 1/7 probability at zero. The two difference sets are reflected translates, not disjoint lines in a single Fano plane.

## Why these tests suffice

For any frequency triple (aδ,bδ,cδ) with a,b,c in {0,1,2}, its multiplier is, up to the scalar phase exp(−icδN), the expectation of exp(iδ(aX+bY+c(N−X−Y))). When exactly two of a,b,c agree, remove the common-frequency factor using X+Y+(N−X−Y)=N. The residual expectation is a marginal at harmonic ±1 or ±2, so vanishes. When all frequencies differ, subtract the common baseline 1. The remaining exponents are −1,0,1, and the test is a pair difference. Its expectation also vanishes. Hence all 18 nonzero admitted characters have zero multiplier. Diagonal terms still have multiplier 1.

The prior correlated lower bound 2π+2 arcsin(1/16) stays valid. The independent bound remains 8π/3. The construction shows that the mixed obstruction is not a certificate for the independent optimum.

## Exact integer replay

```js
const A = [[0,4,5],[1,2,6]];
const words = A.flatMap(v => v.flatMap((x,i) =>
  v.flatMap((y,j) => i===j ? [] : [[x,y,v[3-i-j]]])
)).concat([[3,3,3],[3,3,3]]);
let checks=0;
for(let a=-2;a<=2;++a) for(let b=-2;b<=2;++b){
  if ((!a&&!b) || Math.max(0,a,b)-Math.min(0,a,b)>2) continue;
  const bins = Array(7).fill(0);
  for(const [x,y,z] of words){
    if(x+y+z!==9) throw Error('horizon');
    bins[((a*x+b*y)%7+7)%7]++;
  }
  if(bins.some(n=>n!==2)) throw Error(`character ${a},${b}`);
  checks++;
}
if(checks!==18) throw Error('character count');
```

[Three marked ports](https://github.com/eliottcassidy2000/math/blob/72fcdfc919d33b8339a080596377f067eb6ff414/research/integer-valued-triangle-artin-all-subset-seam-clock.md) explain why both the marginal and the sum already live on one grid, but the all-distinct test needs the directed differences. This is an exact finite named-spectrum readout, not a zero-location or Artin result.
