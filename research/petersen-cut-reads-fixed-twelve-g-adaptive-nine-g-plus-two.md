# A distance-two Moore readout: 12G fixed, 9G+2 with feedback

The disjoint merger-band question has a target distinction worth preserving: detect zero versus two active sites, not necessarily recover the location. Here is an explicit **different physical read bank** relating that decision to the degree-two/degree-three transition. No theorem about the original Collatz register is assumed.

Use G disjoint copies of a graph. The unknown input is either all zero, or the two ends of one edge in one copy are marked 1. A physical edge reports XOR of its endpoint marks, at most once. One report in the whole experiment may be flipped. Decide whether there were any marks.

On the degree-two Moore graph (pentagon C5), even the entire bank cannot do this. On the degree-three Moore graph (Petersen), the exact costs are
```
fixed:     12G
adaptive:  9G+2     for every G≥1.
```
No mixing between the copies is needed for the adaptive upper bound. The corresponding local edit signature is the cut of an adjacent pair, of weight 2(d−1) on a d-regular graph. Thus the jump from degree 2 to 3 changes two observable bits into four, crossing the threshold of three for one wrong bit. The leading 3→5 picture is not an identification of the Petersen graph with a Platonic solid: C5 already has girth five. In the tetrahedron, the same local weight four is available, but complementary edges give the same cut, so one can detect the presence of a marked pair without recovering which edge it was even when there is no error. Petersen has no such complement alias (on a connected graph identical cuts imply the sets coincide or are complements).

## Fixed: an induced matching is the exact deletion certificate

An error-tolerant fixed bank must hit every adjacent-pair cut at least three times. On the pentagon every such cut has size two, impossible. In the Petersen selected subgraph, each vertex needs degree at least two: if it has degree one, its selected neighbor has degree at most three and their cut has at most two selected edges; if it has degree zero, any original neighbor must have selected degree at least three, impossible because the joining edge was not selected. Thus omitted edges form a matching. The endpoints of different omitted edges may not be adjacent by a selected edge, since two selected-degree-two endpoints then have cut weight two. Equivalently the omitted matching must be induced, and this condition is sufficient. An induced matching of size k has 4k edges from its endpoints to the other 10−2k vertices, so 4k≤3(10−2k), hence k≤3. In the chart below, edges (0,5),(2,3),(9,6) are one induced matching of size three. The fixed minimum is twelve per copy. Other copies carry zero information about that input and cannot help.

## Adaptive lower bound: the two-cover cannot be repaired with one swap

On the transcript of all reported zeros, each copy must hit each adjacent-pair cut at least twice. In the chart below, an exhaustive check over the 2^15 edge subsets gives minimum two-cover size nine, with exactly forty such nine-edge banks. No two of the forty are related by swapping a single edge. The check is reproduced below.

Take the first time all G banks have two-covered their cuts on that transcript, and call its last coordinate i. In its copy consider the **critical cuts**: cuts that include i and are hit exactly twice by their just-completed local bank. At least one exists, otherwise that last query was not needed. Change the last zero to 1. The null now uses its error at i; every critical cut uses its error at its single earlier hit, and still predicts truthfully at i. From then on, following zeros, all the critical cuts must be hit by unused queries (on other copies they all predict zero).

If the zero prefix already used at least 9G+1 queries, one extra is necessary. If it used exactly 9G, the bank of the last copy is a nine-edge two-cover. One extra coordinate cannot hit all its critical cuts: if it did, replacing i by that coordinate would yield another nine-edge two-cover, contrary to the no-swap check. Hence at least two queries beyond that prefix are necessary. This proves 9G+2 in either case (and also rules out claiming 9G from the all-zero transcript alone).

## Adaptive upper bound: a concrete physical strategy

In one copy, read the zero spine 0,2,3,4,6,8,9,10,7, using the edge order in the replay below. It is a two-cover. If a first 1 appears at position i on that spine, read the associated spare list in the certificate. A second 1 settles nonzero; if all spares read zero, every alternative is eliminated. Each branch uses at most eleven reads in that copy and no repeat. The check uses exact discrepancy counts, not a heuristic estimate. Scan copies sequentially. A prior all-zero copy is eliminated using nine; there can be only one copy that produces a first 1 and is subsequently rejected (that 1 must be the unique error), after which noiseless scanning does not need more than nine per copy. Thus at most 9G+2 queries.

## Standalone small replay

```js
const E=[[0,1],[0,5],[5,7],[1,2],[1,6],[6,8],[2,3],[2,7],
         [7,9],[3,4],[3,8],[8,5],[4,0],[4,9],[9,6]];
const n=E.length,F=(1<<n)-1, pc=x=>{let c=0;while(x){x&=x-1;c++}return c;};
const bit=x=>1<<x;
const H=E.map(([u,v])=>E.reduce((m,[a,b],i)=>
 m|(((a===u||a===v)!==(b===u||b===v))?bit(i):0),0));
const Q=[];for(let s=0;s<=F;s++){
 if(pc(s)>9||!H.every(h=>pc(s&h)>=2))continue;
 if(pc(s)<9)throw Error("Smaller two-cover");Q.push(s);
}
if(Q.length!==40)throw Error("Wrong number");
for(let i=0;i<Q.length;i++)for(let j=0;j<i;j++)
 if(pc(Q[i]^Q[j])===2)throw Error("Swappable minimum covers");
const plan=[[0,31456],[2,30048],[3,22288],[4,31104],[6,14848],
            [8,30848],[9,27648],[10,24608],[7,18432]];
let u=0;
for(const [i,r] of plan){
 if((u&bit(i))||(r&(u|bit(i)))||pc(u|bit(i)|r)>11)throw Error("Invalid reads");
 // Earlier zeros, then a 1 at i, then all-zero spare results.
 for(const h of H)
  if(pc(h&(u|r))+1-((h>>i)&1)<2)throw Error("Live alternative");
 u|=bit(i);
}
if(!H.every(h=>pc(h&u)>=2))throw Error("Bad all-zero branch");
console.log(Q.length,pc(u));
```

This transfers the fault-budget question by changing the edge supports of a single signal, not by copying bits or asserting that a Collatz merger supplies Petersen cuts. A ternary Pythagorean tree also has three *children* and a separate parent at an internal node, not the same port accounting as a cubic graph with one parent and two forward ports. The [atlas geometry card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md) keeps those carrier choices separate.
