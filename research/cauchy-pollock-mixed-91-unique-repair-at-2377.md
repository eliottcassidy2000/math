# The exceptional prime 2377 gives exactly one repair of the sharp 91-boundary packet

Take a=179k and Q=865228k², the [sharp mixed-91 scaling ray](https://github.com/eliottcassidy2000/math/blob/53805ab43b53fbf86d39c05e3082fa8a397a0bfb/research/nemenyi-pollock-mixed-91-sharp-hexagonal-positivity-radius.md). Count representatives by their pair (|x|,|y|), as signs only permute the packet. Then:

* No split prime in k: no strict positive packet.
* The split part of k is exactly 2377 to exponent one: **exactly one** strict positive packet.
* Every other k with a split prime: **at least two** strict positive packets.

This strengthens the existing existence decision, not the general Pollock conjecture. [Euclid's distinctness and nonzero-term proof](https://github.com/eliottcassidy2000/abstract-structures/blob/68af0ba7102235534de7feae6449d7209fcc5416/abstract-concepts/pollock-mixed-91-critical-shell-dilations.md) applies to these strict packets.

## Two covers miss different things

Use the angular notation of the [independent equality proof](https://github.com/eliottcassidy2000/math/blob/b354e580f28671235d9e9740bf5cc44d72076f80/research/cauchy-pollock-mixed-91-equality-scale-dichotomy.md): α,β are the two wall angles with β−α=s, g=2δ, h=2(ε−δ), and 2g+h+s=60°. The seed has available directions ± of −α,g−α,g+h−α,2g+h−α. A shifted angle θ is admissible for a seed direction c precisely in one of the open intervals with endpoints c±α and c±β.

The first chain of intervals is
```
(0,s), (g−α−β,g−2α), (g+h−α−β,g+h−2α), (g,g+s).
```
It covers (0,30°] using the strict overlaps g<2β, h<s, and 2α<h. A second chain (using other signed seed directions at the overlap) is
```
(0,s), (2α,α+β), (α+β,2β), (g,g+s).
```
It covers the same range except at the isolated point α+β. In the first chain the centers are −α,g−α,g+h−α,g−α; in the second they are −(2g+h−α) modulo 60°, α, −(2g+h−α) modulo 60°, and −(g+h−α) modulo 60°. The two sets of centers are disjoint. In particular for every θ≠α+β with 0<θ≤30° there are at least two distinct signed repaired directions.

Their possible identification after reflecting x, or adding a unit rotation, is ruled out for a **new** split prime p∤865228: the seed elements all have zero valuation at both prime factors over p; after a single signed transfer the difference of these two valuations is the same nonzero number for all repaired directions. Conjugation changes its sign, and multiplication by a unit cannot change either valuation. Thus the two repaired directions yield two distinct absolute coordinate pairs. A strict pair has y>0 and the unique largest shifted index is 3a+y, so different absolute pairs are different unordered packets.

## When can the chains meet at the missing point?

The rotation at α+β is exactly (2327+280√−3)/2377, computed by multiplying the conjugates of the two wall directions and changing the sign. Equivalently it is −(5−28√−3)²/2377. Hence its valuations are supported at the prime pair over 2377. A split-prime transfer folded to this angle must use that prime (valuation support is unchanged by taking inverses and units). Therefore every fresh split prime repairs at least twice. The only split primes already in 865228 are 7,13,2377. The first two have the explicit double witnesses listed below; scaling those witnesses gives two for every multiple of the respective prime. At 2377 itself the exact enumeration has one repair, and at its square the three displayed witnesses already suffice. Multiplying by an inert or ramified-only scale creates no extra representatives, by the same norm valuation argument as in the existence criterion.

```js
const Q0=865228n;
// Multiple direct witnesses per repairing factor:
for(const [k,pairs] of [
 [7n, [[605n,3743n],[1208n,3694n]]],
 [13n,[[1072n,6954n],[1408n,6934n]]],
 [2377n**2n,[[852641785n,2994133379n],[223380145n,3031589429n],[327531016n,3028433342n]]]
]){
 const a=179n*k,Q=Q0*k*k;
 for(const [x,y] of pairs)
  if(x<=0n||x>=a||y<=0n||y>=3n*a||(x+y)%2n||x*x+3n*y*y!==Q)throw Error([k,x,y]);
}
// Exhaust the first 2377 scale with exact endpoint checks:
const k=2377,a=179*k,Q=865228*k*k,good=[];
for(let x=0;x<a;x++){
 const m=Q-x*x;let y=Math.floor(Math.sqrt(m/3));
 while(3*y*y>m)y--; while(3*(y+1)*(y+1)<=m)y++;
 if(y<3*a&&((x+y)&1)===0&&x*x+3*y*y===Q)good.push([x,y]);
}
if(JSON.stringify(good)!=="[[358705,1259627]]")throw Error(JSON.stringify(good));
```

Compare the [first persistent corner twin](https://github.com/eliottcassidy2000/math/blob/1b1e7f5384339df2302876130b8823825351376b/research/gauss-pollock-corner-first-height-alias.md), where two distinct solutions come from a different reflection, and the [two-single split-prime packet counts at radius 27](https://github.com/eliottcassidy2000/math/blob/04bdadc0b643057d65c3f1ab6ed3f5e9c94d8beb/research/heraclitus-pollock-two-single-split-primes-exact-packet-counts.md), where the count depends on the full angle profile. Here two interval covers plus valuation support force an isolated one-packet exception.
