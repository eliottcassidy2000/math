# The 820-vertex norm complex comes from two punctured three-tori

[Shannon’s square replacement and integral homology](https://github.com/eliottcassidy2000/math/commit/ba93fd545f6818b061c626e73ac540812628b412) leave the fundamental group open. The same two cyclic blocks admit a short presentation of their actual attaching walks, before abelianization. Each is the two-skeleton of an 820-sheeted torus cover, up to homotopy. In particular the norm clique complex X has

    π₁(X) ≅ Z³ * Z³ * F_(1434).

More precisely, it is homotopy equivalent to two copies of the standard two-skeleton of the three-torus, together with 1,434 circles and 1,638 two-spheres, joined by wedge. This recovers the two Betti numbers, but also determines the nonabelian fundamental group.

## The cyclic block as a presentation complex

Use the square model Y from the cited result. The block Y₁ is the square subcomplex with center orbits represented by

    A = {0,1,10,91},      B = {0,1,−90,−9}

in Z/820. The other block Y₂ is its Frobenius copy (multiply addresses by 3). Each is connected: at original vertices the shift 1 in the first block, respectively 3 in the second, connects all 820 vertices by paths through the centers. Translations act freely on each block and its cells: the original and center vertex orbits are free, and every square has one center of each of its two types. Thus the quotient map of each block is an ordinary 820-sheeted covering.

In Y₁/(Z/820), collapse the two spokes from port 0 to their respective centers. They form a tree. Each remaining spoke can be read as a based loop by first going backward along its center's 0-spoke. Use a,b,c at the A-ports of offsets 1,10,91, and d,e,f at the B-ports of offsets 1,−90,−9. Orient the original exotic edges by positive shifts 1,9,10,81,90,91. Each square compares the two walks through its two centers. Here are the attaching walks, keeping the letter order:

| Shift | A walk | B walk |
|---:|---|---|
| 1 | a | d |
| 9 | a⁻¹b | f⁻¹ |
| 10 | b | f⁻¹d |
| 81 | b⁻¹c | e⁻¹f |
| 90 | a⁻¹c | e⁻¹ |
| 91 | c | e⁻¹d |

For example, the length-81 shift runs from port 10 to 91 in A and from −90 to −9 in B. The table is reproduced directly from the marked ports below.

Eliminate d=a, f=b⁻¹a, e=c⁻¹a using the shifts 1,9,90. A relator in which the eliminated edge occurs just once lets one replace that edge by the prescribed path; this is a homotopy equivalence of the presentation complexes, not just an isomorphism of fundamental groups. One can first do the elementary collapse with the other cells unattached, then attach those cells along the retracted loops. The shifts 10 and 91 become the commutators of a with b and c. Modulo the homotopies furnished by these two attached disks, the shift-81 attachment b⁻¹c=e⁻¹f=a⁻¹cb⁻¹a becomes the remaining commutator b⁻¹c=cb⁻¹. The final presentation complex is the standard two-skeleton of T³.

The covering homomorphism on fundamental groups is the voltage map Z³→Z/820 sending (a,b,c) to (1,10,91); for the other block multiply all voltages by 3. For example the subgroup kernel of the first map has basis (820,0,0),(−10,1,0),(−91,0,1) in the original torus coordinates. This proves that both block fundamental groups are Z³. Covering-space lifting transports the homotopy equivalence of quotient two-complexes to their corresponding covers. The block is thus homotopy equivalent to the two-skeleton of the cubically cellulated covered torus, itself an ordinary T³ with 820 three-cells. These are elementary applications of the [covering and homotopy constructions in Hatcher](https://pi.math.cornell.edu/~hatcher/AT/AT.pdf).

## Reassemble the blocks and spread

The two square blocks share exactly the 820 marked vertices. The 205 remaining, subfield-spread tetrahedra are contractible stars attached at four such vertices apiece; they carry no exotic square. This is a graph of spaces with the two block spaces and 205 stars as its 207 vertex spaces. There are 820 point-identification edges between the block spaces, and another 4·205 point attachments for the stars. The graph is connected and has 1,640 edges, so it contributes 1,434 free circles. More explicitly, replace each point identification by an interval in its homotopy pushout. Paths inside each connected vertex space homotope all interval endpoints to a single basepoint there. Contract a spanning tree of the resulting incidence graph. This yields the wedge of the two blocks and the 1,434 circles, and proves the displayed free product.

To see the higher wedge statement, a torus with 820 cubical three-cells has a two-skeleton homotopy equivalent to that torus minus one small open ball from the interior of each three-cell: radially retract each punctured cube onto its boundary. Join the holes by disjoint arcs forming a tree and enclose them in one regular-neighborhood ball. The exterior is a once-punctured three-torus. The part inside the enclosing ball is a ball with 820 holes, homotopy equivalent to a wedge of 820 two-spheres. Its outer sphere represents the sum of the inner spheres (orient them accordingly). Gluing it to the exterior imposes just that primitive sphere relation: use a unimodular change of sphere basis taking the sum to one generator, and the gluing identifies that single generator with the exterior boundary sphere. The other 819 two-spheres remain as wedge summands. The punctured torus with one hole retracts to the ordinary one-cube torus two-skeleton. Doing this in both blocks proves the claimed homotopy type. As a check it gives b₁=1,440 and b₂=2·(3+819)=1,644.

## Port replay

```js
const A=[[0,""],[1,"a"],[10,"b"],[91,"c"]];
const B=[[0,""],[1,"d"],[-90,"e"],[-9,"f"]];
function walk(T,n){
 const pairs=T.flatMap(([p,u])=>T.filter(([q])=>q-p===n)
  .map(([,v])=>[u&&u+"^-1",v].filter(Boolean).join(" ")));
 if(pairs.length!==1)throw Error("edge");
 return pairs[0];
}
const shifts=[1,9,10,81,90,91];
const got=shifts.map(n=>[walk(A,n),walk(B,n)]);
const want=[["a","d"],["a^-1 b","f^-1"],["b","f^-1 d"],
            ["b^-1 c","e^-1 f"],["a^-1 c","e^-1"],["c","e^-1 d"]];
if(JSON.stringify(got)!==JSON.stringify(want))throw Error("attaching walks");
const free=820+4*205-(2+205)+1;
if(free!==1434||free+6!==1440||2*(819+3)!==1644)throw Error("wedge counts");
console.log({got,free});
```

Archive links: [Cayley coordinates](https://github.com/eliottcassidy2000/math/commit/a7e0c81b040253cb5546b0a0b27aec9bff107571) retain the signed translation on each port, [Pfaffian overlaps](https://github.com/eliottcassidy2000/math/commit/0746e3e5c12d852e4a4790a9b3a6df6f16fcf918) separate edge gluing from triple coincidences, and [winding a capped strip](https://github.com/eliottcassidy2000/math/commit/bc724afcf64c39bbd25129ad301ad1295fe83928) motivates checking the actual attaching walks rather than their abelianized ranks.
