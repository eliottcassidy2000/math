# The exact four-gap mass at a positive divisible depth-three cell

For positive integer half-gaps g=(a,b,c,d), call the word 3-admissible if its five partial sums, including zero, omit a residue modulo 3. Every four consecutive half-gaps of primes greater than 3 is 3-admissible, since multiplication by 2 simply permutes the residues. Let q≥2 and require the depth-three absolute difference to be a positive multiple of q. Then the least total half-gap mass is exactly

    q+6    if q=0 or 1 mod 3;
    q+8    if q=2 mod 3.

For q≥3 and 3 not dividing q, at most two consecutive sliding windows of a positive divisible run can attain this local minimum. This adds an explicit cost to the [sign-free Mersenne pulse bound](./weil-gilbreath-sign-free-variation-and-mersenne-mass.md). Unlike the [minimum-range obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/8b9a7d8fee1814444197cfa25cad73c5a346e7d0/research/gilbreath-depth-three-minimum-range-all-signs.md), no assumption is made that the range is q.

## Finite certificate for every modulus

An attaining local word is (1,2,1,q+2) in the first case, and (1,2,q+4,1) in the second. The depth-three value is q and the partial-sum test succeeds. To prove minimality it suffices to exhaust total mass at most q+8. Differencing contracts range, so the largest gap is at least q+1. Choose a position for a largest gap and write it as q+h; the other three are positive and h plus their sum is at most eight. Thus all four constant parts lie between one and five. Trying every position (without requiring the designated entry to be maximal) is safe: it checks a superset of all possible contenders and every listed tuple still satisfies the same true output and residue tests.

For each fixed template and q>40, all comparisons through depth three have stable affine signs: the intercept in row j has magnitude at most 5·2^j, so any nonzero integer slope determines the sign there. Hence the final form is A q+B, with |B|≤40. For q>40, positive divisibility holds iff B=0 and A>0. The wheel test then depends only on q mod 3. Check q=2,…,40 and the three representatives 41,42,43. In a streak of equal minimum-mass windows, equality of consecutive sums forces the entering gap to equal the leaving gap. Thus three consecutive minima would appear as three consecutive cyclic rotations in the certified minimum set. The same finite check excludes them when q≥3 and 3 does not divide q (q=2 is not included in this streak claim). At q divisible by 3, all four rotations of (1,2,1,q+2) attain the minimum, so the period gives arbitrarily long 3-admissible tapes, not actual prime runs.

Here is the complete small certificate:

```js
const Z=a=>{for(let i=0;i<3;i++)a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));return a[0]};
const ok=a=>{let r=0,m=1;for(const x of a){r=(r+x)%3;m|=1<<r}return m!==7};
for(let q=2;q<=43;q++){
 const target=q+(q%3===2?8:6), S=new Set;let min=Infinity;
 for(let j=0;j<4;j++)for(let h=1;h<=5;h++)
 for(let a=1;a<=5;a++)for(let b=1;b<=5;b++)for(let c=1;c<=5;c++){
  if(h+a+b+c>8)continue;
  const w=[a,b,c];w.splice(j,0,q+h);
  const z=Z(w), s=q+h+a+b+c;
  if(z===0||z%q||!ok(w))continue;
  min=Math.min(min,s);if(s===target)S.add(w.join(","));
 }
 if(min!==target)throw Error("mass "+q);
 if(q>=3&&q%3)for(const x of S){
  const w=x.split(","), rot=a=>[...a.slice(1),a[0]];
  if(S.has(rot(w).join(","))&&S.has(rot(rot(w)).join(",")))throw Error("streak "+q);
 }
}
```

For an actual L-cell run, the L sliding-window sums are at most four times the total half-gap mass of its support. If q≥3 and 3 does not divide q, this gives the sign-free mean-height constraint

    4·total half-gap mass ≥ L(q+6+2·1_{q=2 mod 3}) + floor(L/3).

The added unit per three windows comes from at least one nonminimum among three. This is a mass lower bound, not an upper bound for the longest run. The [frozen-chamber lift](./gilbreath-frozen-sign-chambers-admissible-prime-gap-lift.md) explains why the local minimizers are only admissible tapes; the [depth-three sign criterion](./weil-gilbreath-depth-three-endpoint-sign-classification.md) explains why a single endpoint residue cannot certify the positive folded value. The cutoff resembles the [alphabetic-path order effect](https://github.com/eliottcassidy2000/abstract-structures/blob/384d9551e0ed2e2905aee55944c149658431e413/abstract-concepts/moonshine-alphabetic-path-optimal-order-count.md): the minimum mass is a scalar, but joining minimizing windows requires preserving the ordered placement.
