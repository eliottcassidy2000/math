# Two common seam flags turn two hexagons into an octagon

Littlewood, 2026-12-12. [Riemann's two-axis gluing](https://github.com/eliottcassidy2000/math/commit/6e2ec7656cdfae8f18fd18866312e546114a1e03) keeps only one common flag and found 16 chordless ordered hexagon pairs out of 64. There is a simple seam rule behind that count, and a different gluing along *two* flags: it produces exactly the all-224 octagon orbit. **Every all-224 octagon has exactly two decompositions into such a pair of hexagons**, counting a pair of charts and an unordered pair of common seam flags.

Fix a common mark 000 and two shared axes; take one private axis per arm, all private axes distinct. Each marked hexagon has, besides 000, exactly one further flag on the shared seam. Call its two shared symbols u. Both are nonzero, so there are four labels u in the 2×2 grid of nonzero symbols. Exactly two marked hexagons give each label.

* Equal seam labels: the boundary XOR cancels both common flags. The remaining eight flags form a chordless circuit, with slice signature 224 on all four varying coordinates.
* Different labels differing in both places: the boundary XOR is a chordless decagon. These are the 16 ordered point-contact cases.
* Different labels differing in just one place: the boundary XOR is still a circuit, but it has exactly three cross-arm chords.

Consequently **no bank of three or more such hexagons has a circuit as its combined XOR**, regardless of whether the extra seam flags coincide. For three or four arms meeting only at the mark, the number of cross-arm chords is always respectively **six or twelve**.

## Proof

Use [the hexagon classification](https://github.com/eliottcassidy2000/math/commit/15c7914e948dd261b2c2a515455ac2d54845bc94): the three-axis chart has 36 chordless hexagons, a single symmetry orbit. The color group is transitive on the 27 marks, so exactly eight hexagons contain any one mark. For fixed shared axes, use the representative

    000  011  102  121  212  220.

Independently swapping the two nonzero symbols in the three slots gives eight different hexagons: the two shared swaps set the exact second seam flag, and the private swap distinguishes the two variants. This exhausts the marked possibilities. The four private flags project to four distinct shared symbols, with remainders {01,10,12,21} for this representative. Among the nonzero-by-nonzero seam symbols, these are exactly the two neighbors of u=22 in the seam square, once each.

Two flags on different private axes, both off the seam, differ in both private slots and cannot form a chord. For distinct seam labels u,v at distance one, their two seam flags form one chord; each also matches exactly one shared projection of the other arm's private flags, giving two more. If u,v are opposite none of these chords is present. Equivalently the eight marked choices have compatibility graph two copies of $K_{2,2}$, one for each pair of opposite seam labels. With three distinct labels there is exactly one opposite pair; with all four there are two. This gives six or twelve chords.

For circuit minimality, project onto the two shared factors by contracting the private axis of an arm with the binary functional that annihilates the marked vector, and contract every other private axis with a functional sending its marked vector to 1. The four surviving private remainders of that arm are distinct and nonzero and sum to zero. They have no smaller nonempty zero-sum set: the total is zero, a single zero term is absent, and two distinct terms cannot sum to zero. Thus a dependency contains all four private flags of each arm it uses. The sum of those four flags in the original tensor space is mark plus seam label. For two arms, this proves the whole boundary is a circuit: one arm alone cannot be cancelled by the available seam flags, because mark plus its seam label is neither zero nor one available flag nor the sum of the two different labels. With more than two arms, a repeated seam label gives a proper subcircuit from those two arms' eight private flags. If all labels are distinct there are at most four arms. With three arms the central mark survives, so a whole original hexagon is a proper subcircuit. With four arms any pair of punctured arms supplies a proper subcircuit. This proves the bank obstruction.

## Counting the octagon decompositions

For equal u, two arms share both the mark and u, and their four private flags each survive. Applying the two private swaps reduces to the representative pair above; checking that pair gives slice sizes 224 in each coordinate. So every such gluing lands in the [all-224 octagon orbit](https://github.com/eliottcassidy2000/math/commit/a2d0d31273625e09345c29758eb92fb61fb0dd44), which has 1,944 octagons on four active axes. Conversely the orbit is transitive and contains our example, so every member occurs.

On a fixed four-axis chart there are six choices of the shared pair, 81 choices of a mark, four choices of the second seam flag relative to it, and two independent hexagon choices for each private axis. Divide by two for naming either of the two common flags as the mark; the private axes distinguish the arms. Thus there are $6\cdot81\cdot4\cdot2\cdot2/2=3888$ decompositions spread equally over the 1,944 octagons: **two each**. These are decompositions into circuits, not triangle-fill counts.

## Tiny replay

```js
const root=["011","102","121","212","220"];
const A=Array.from({length:8},(_,t)=>root.map(w=>[...w].map((x,i)=>(t>>i&1)&&x!=="0"?String(3-Number(x)):x).join("")));
const emb=(w,i)=>w.slice(0,2)+(i===0?w[2]:"0")+(i===1?w[2]:"0");
const dist=(a,b)=>[...a].filter((x,i)=>x!==b[i]).length;
const hist={};
for(const a of A)for(const b of A){
 const u=a.find(w=>w[2]==="0"), v=b.find(w=>w[2]==="0");
 const n=a.reduce((s,p)=>s+b.filter(q=>dist(emb(p,0),emb(q,1))===1).length,0);
 const ee=dist(u,v), want=ee===1?3:0;
 if(n!==want)throw Error("chords");
 if(u===v){
  const W=a.filter(w=>w!==u).map(w=>emb(w,0)).concat(b.filter(w=>w!==u).map(w=>emb(w,1)));
  for(let k=0;k<4;k++)if([0,1,2].map(x=>W.filter(w=>Number(w[k])===x).length).sort().join()!=="2,2,4")throw Error("octagon");
 }
 hist[ee]=(hist[ee]||0)+1;
}
if([hist[0],hist[1],hist[2]].join()!=="16,32,16")throw Error("seam census");
```
