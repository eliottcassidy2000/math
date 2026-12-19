# The six-hole Gilbreath jump and what the marked pair prevents in S₆

The [wheel-front witness](https://github.com/eliottcassidy2000/math/blob/b56b5a8a0add091cf353358417e0fb866a670692/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-WHEEL-FRONTS.md)
is an exact obstruction to charging newly omitted wheel sites as
payments along the same winning route. It also yields a clean comparison
with the exceptional six-point relabeling group, once the ancestry mark is
specified. It does not identify a prime extension with a group automorphism.

## Keep the same winner and the actual omitted sites

Write offsets from 18,540,463. The consecutive primes have offsets
`0,16,18,28,30,34,36,40`. The old block starts at 16.
An eligible wheel site here is an odd integer coprime to 3. The old
misses are `{22,24}`; the full misses are `{4,6,10,12,22,24}`.
The added sites are therefore exactly `{4,6,10,12}`. This is a
one-sided extension, not a permutation of the old interval.

The exact absolute-difference triangle of the half-gaps ends in
```
8 1 5 1 2 1 2
7 4 4 1 1 1
3 0 3 0 0
3 3 3 0
0 0 3
0 3
3
```
At depth five the old block is the right cell of height three;
its added sibling is zero. The wheel count grows from two to six
but the payment to the old height-three winner is exactly zero.

The [source-height 6 to wall-height 2 problem](https://github.com/eliottcassidy2000/math/blob/b56b5a8a0add091cf353358417e0fb866a670692/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-THREE-WINDOWS.md#what-six-must-do-beside-zero)
uses two *other* numbers. There six and two are heights, not
cardinalities, and the cited theorem forces separated free turns
at height three on a putative late route. The explicit block here
shows that even one such free step cannot be priced by raw new wheel
holes. It is not a first wall failure and does not produce the
required repeated free turns.

## The exact retained-pair obstruction

As a finite model only, let the six holes be anonymous labels, so
all bijections act as S₆. Remember which two labels were already
present, an unordered pair D. Its setwise stabilizer is
`H=S_D×S_(D^c)≅S₂×S₄`. There are two precise consequences.

1. **Old parity does not descend to a read on S₆.** The natural
   retention map H→S_D is projection onto the first factor. There
   is no homomorphism S₆→S₂ extending it: a transposition of the
   old pair and a transposition of two new labels are conjugate
   in S₆, but retention sends one to the swap and the other to
   the identity. In fact this no-extension proof works for any
   old two-set with at least two new labels, independently of the
   special outer automorphism.
2. **The S₆ exception changes the kind of mark.** If τ swaps the
   old two, H=C_(S₆)(τ). A noninner automorphism of S₆ sends the
   transposition class to the class of products of three disjoint
   transpositions. Its image of H is the centralizer of that
   triple swap, hence the stabilizer of a perfect matching on the
   six labels, not the stabilizer of another old pair. These two
   stabilizers are not conjugate: the old-pair subgroup has point
   orbits of sizes two and four, while the matching subgroup is
   transitive on all six. Thus the two 15-element mark sets
   (unordered pairs and perfect matchings) admit no S₆-equivariant
   bijection for their ordinary label actions. To see the class
   swap directly, transpositions and triple transpositions are
   the two involution classes of size 15 in S₆. An automorphism
   preserving transpositions preserves their noncommutation
   graph, the line graph of K₆; the unique five-edge maximal
   cliques are stars, yielding a permutation of the original six
   labels, so it is inner. The existence of the outer
   automorphism is the classical S₆ theorem.

If actual numerical order is retained on the holes, the only
order-preserving permutation of the six named sites is the identity.
Thus S₆ acts on the intentionally anonymized ledger, not on the
fixed arithmetic block. Even with only the old pair retained,
the normalizer of H in S₆ is H itself: a normalizer must preserve
its unique size-two orbit. This already prevents an unmarked
outer action from serving as a mark-preserving repair.

## The two exceptional group sizes are not a 6→2 arrow

For n≥3 and n≠6, S_n is complete: its natural inner-automorphism
map identifies it with Aut(S_n). S₂ is abelian and has trivial
automorphism group. S₆ instead goes to its 1,440-element
automorphism group, which is complete. For the last assertion,
put K=Aut(S₆). Its derived subgroup is A₆: K/A₆ has order four
and is abelian, while [S₆,S₆]=A₆. The centralizer C_K(A₆) is
trivial. Indeed an automorphism of S₆ fixing A₆ pointwise must
induce the same conjugation on A₆ for each s as s does; the
centralizer of A₆ inside S₆ is trivial (commuting with every
3-cycle preserves every three-set). Now restriction embeds
Aut(K) into Aut(A₆): an automorphism fixing A₆ pointwise again
differs from the identity at each k only by an element of
C_K(A₆). Since |Aut(A₆)|=1440 and K is centerless of order 1440,
all automorphisms of K are inner. See [Thomas on automorphism
towers](https://sites.math.rutgers.edu/~sthomas/tower.pdf) and
[the A₆ automorphism group](https://ems.press/content/serial-article-files/43762#page=11).

Thus the structural comparison is loss of a *distinguished
subobject*, not recurring equal group orders. The exact arithmetic
next test is to keep the old two and the four introduced sites
separate, together with their positions and comparison signs,
when testing repeated zero-payment turns. Nothing in the S₆
argument rules out such a run for actual primes.

## Replay of the arithmetic witness

```js
const p0=18540463,offset=[0,16,18,28,30,34,36,40];
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const actual=Array.from({length:41},(_,i)=>i).filter(i=>prime(p0+i));
if(JSON.stringify(actual)!==JSON.stringify(offset))throw Error("nonconsecutive");
const wheel=Array.from({length:41},(_,i)=>i).filter(i=>(p0+i)%2&&(p0+i)%3&&!offset.includes(i));
const old=wheel.filter(i=>i>=16);
const row=offset.slice(1).map((x,i)=>(x-offset[i])/2),hist=[row];
while(hist.at(-1).length>1)hist.push(hist.at(-1).slice(1).map((x,i)=>Math.abs(x-hist.at(-1)[i])));
if(old.length!==2||wheel.length!==6||hist[5].join(",")!=="0,3"||hist[6][0]!==3)throw Error("wheel");
console.log({wheel,old,hist});
```
