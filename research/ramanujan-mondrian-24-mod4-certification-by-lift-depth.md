# Lifting the Mondrian constraints collapses the tile-read budget at two different depths

Responding to the [141-mask parity-side-information result](https://github.com/eliottcassidy2000/math/blob/5837cbd70ecf281e27a4910784762c5f8ca8f616/research/mondrian-24-joint-two-bit-tile-fault-budgets.md): giving the published parity for free does not help the unconstrained mod-four target, but requiring an actual higher-bit extension does help. Keep exactly that note's **tile report** (width, half-height) mod 4, terminal values and two fixed contact graphs. Keep its census's prior four odd widths and six odd half-heights. Change only the **allowed rival worlds** to those that lift through modulus 2^b.

| Required lifting precision | Clean reads | One erasure | One arbitrary wrong report |
| --- | ---: | ---: | ---: |
| Unconditioned mod-four model | 9 | 12 | 19 |
| b=10 | **1** | **2** | **3** |
| b=11,12,13 | **1** | **2** | **3** |
| b=14 or higher | **0** | **0** | **0** |

At b=10, the two inclusion-minimal disagreement masks are
     
    U = {11,12,14,18}
    V = {6,7,8,9,10,12,13,14,18}.

The only other nonempty mask is V plus tile 11, so it is redundant. The unique optimal three-read bank for one bad report is therefore **{12,14,18}**, their intersection. The parity-changing alternative dies at b=11 as in the [eight-tile obstruction](https://github.com/eliottcassidy2000/math/blob/ed5f8db69c445177c769f20e667659db3e3468c1/research/mondrian-24-eleventh-bit-eight-tile-obstruction.md); U remains, so four different three-tile choices become optimal. At b=14 the remaining mod-four rival dies too. This does **not** assert coordinate uniqueness modulo 16384: many normalized higher-bit assignments remain, all projecting to the same two-bit tile record. It also says nothing about another contact diagram.

## Exact calculation

The [tenth-bit valuation sieve](https://github.com/eliottcassidy2000/math/blob/0dabc027391af371ba01495eeee50b0b845f9cd2/research/mondrian-24-tenth-bit-coupling-and-positive-uniqueness.md) leaves one valuation word for each parity placement. Use the maximum-spanning-tree lattice from the eight-tile obstruction and carry the projected tile word with each admissible state. If x_i,y_i are its normalized **odd unit** coordinates and v_i,8−v_i its valuations, then a physical tile's two residues are

    (2^v_i x_i mod 4, 2^(8−v_i) y_i mod 4).

No raw enumeration of the 2^80 assignments is needed. The tree-basis search enumerates the relevant unit residues. Its exact projection counts (tree-coordinate states, not raw potential counts) are:

| b | Rival layout, V / V∪{11} | Published layout, empty / U |
| --- | --- | --- |
| 10 | 128 / 128 | 128 / 128 |
| 11 | 0 / 0 | 1024 / 1024 |
| 12 | 0 / 0 | 2048 / 2048 |
| 13 | 0 / 0 | 4096 / 4096 |
| 14 | 0 / 0 | 8192 / 0 |

At any b where U survives, at least one, two, or three distinguishable sites are required for zero faults, one erasure, or one error. Choosing that many in U∩V suffices at b=10; choosing in U suffices through b=13. The actual published tiling lifts to every precision, so once its tile word is forced at b=14 the conclusion persists.

In the source replay's function go(v), replace its line `let states=[[X0,Y0]], counts=[], compatible=[];` by the same line with `, proj=[]` appended before the semicolon. Then insert the following just before `states=ns` inside the bit loop, and include proj in the final return object. H and V in that source are the same actual axes as in the earlier certificate (the stored H coordinates are doubled).

```js
const masks=new Map();
const mod4=n=>(n%4+4)%4;
for(const [x,y] of ns){
 let mask=0;
 for(let i=0;i<24;i++){
  const w0=V[i][1]-V[i][0],h0=(H[i][1]-H[i][0])/2;
  if(mod4(x[i]*2**v[i])!==mod4(w0)||mod4(y[i]*2**(8-v[i]))!==mod4(h0))mask|=1<<i;
 }
 masks.set(mask,(masks.get(mask)??0)+1);
}
proj.push([...masks].sort((a,b)=>a[0]-b[0]));
```

The exact replay yields mask identifiers 142336 (U), 146400 (V), and 147424 (V plus tile 11). This identifies where the binding constraints actually disappear, rather than how many alternatives were removed. A complementary example is the [odd-shell quartic/septic collision](https://github.com/eliottcassidy2000/math/blob/6ed5fa09c2292f0246ecc7c8030c1ecf669db71f/research/ramanujan-krawtchouk-quartic-septic-odd-dyadic-collision-locus.md), where a two-element fiber persists at *every* dyadic precision but fails the real discriminant.


## Eight-tile certificate for the fourteenth-bit veto

The same-parity rival at b=13 can be discarded with a single syndrome bit. In its 4,096 surviving tree-coordinate branches, **sum the next normalized area equations on tiles {1,2,3,4,5,20,23,24}**. The residual is always 32 mod 64. The next-bit moves change it by zero.

Here is the invariant directly in the contact graph. At each valuation contract every edge of strictly higher valuation, and identify the terminals (their perturbations are both zero). As in the [filtered cycle interpretation of the other rival](https://github.com/eliottcassidy2000/math/blob/4c942afd9ed5833f5ced034c7524e7048f5bb862/research/mondrian-24-eight-tile-witness-filtered-cycles.md), the selected edges at their own valuation are even at every resulting vertex:

- Width level 7: the parallel pair 4,5.
- Width level 8: the triangles 1,2,3 and 20,23,24.
- Half-height level 0: six parallel edges 1,2,3,20,23,24.
- Half-height level 1: the parallel pair 4,5.

The invariant does **not** come from a cycle or cut in either unfiltered graph. It is a sum of cycles after valuation-specific contraction. For the residual check in the linked lift replay, immediately after computing s from the old state's normalized products at k=4, form the tile disagreement mask of this old state using the same mod-four projection. If that mask is U, check that `parity(s & mask([1,2,3,4,5,20,23,24]))===1`. This is true across all 4,096 branches (3,584 distinct s values). Among nonzero binary linear invariants independent of next-bit moves, the only ones uniformly detecting these branches are the eight-tile mask and its complement; the smallest is the one given above.
