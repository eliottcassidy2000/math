# Perfect matching cuts give a stricter rainbow-menu lower bound

Extend the [rainbow menu equivalence and quaternary calculation](https://github.com/eliottcassidy2000/math/blob/6dc812ed265ad60fbbb5990e61a952d9269085f1/research/cauchy-rainbow-menu-ternary-counts-and-quaternary-cutoff.md). There are n=2q−1 named menu positions and q symbols per coordinate. Each menu forbids its named symbol in each coordinate. Thus every q−1 menus share one word; our earliest possible two-word obstruction requires every q-subset of menu positions to be rainbow in some coordinate.

For q≥3, write N=binom(2q−1,q) and M=2^(q−1). Then the number d of necessary coordinates satisfies

    d ≥ ceil((N−1)/(M−1)).

In particular **nine five-symbol menus require between nine and ten coordinates**. The lower bound holds for every partition into digit classes, not just balanced ones. The included witness reaches ten; nine remains open in this note.

## Marked matching model

A coordinate covers the transversals of its q symbol classes. The product of class sizes is maximized uniquely up to order by a singleton and q−1 pairs. The maximum is M; all unbalanced coordinates cover at most M−1 (and a nonsurjective coordinate covers zero).

For a balanced coordinate, add one distinguished auxiliary vertex and pair it with the singleton. This turns the coordinate into a perfect matching on 2q vertices. Identify each old q-subset with the balanced cut whose chosen shore excludes the auxiliary vertex. It is rainbow iff every matching edge crosses that cut.

Two perfect matchings, even when some edges coincide, form alternating even cycles (use a doubled edge as a two-cycle). Every properly alternating 2-coloring has balanced shores, with a choice on each component. If there are c components, there are exactly 2^(c−1) common rainbow q-subsets after fixing the auxiliary vertex's color. In particular each pair of balanced coordinates overlaps. If b>0 coordinates are balanced, their union has size at most 1+b(M−1): every new coordinate overlaps the first. The d−b unbalanced coordinates each add at most M−1. If b=0 the bound is stronger by one. Comparing with N proves the claim. At q=5, N=126 and M=16, so the coarse capacity bound 8 cannot be attained.

The matching picture suggests a direct continuation: can a size-nine family cover all cuts, possibly using nonbalanced coordinates? It also gives a probabilistic upper bound of O(qN/M) for arbitrary q: for a uniformly sampled perfect matching, every balanced cut has probability M/N of being crossed, so d random matchings leave expected uncovered count N(1−M/N)^d. In particular there is a matching family with O(√q·2^q) coordinates, while the lower bound is Ω(2^q/√q).

## A general three-term tail in the number of coordinates

Here q≥3 is fixed and d tends to infinity. Independently label all n positions in every coordinate, uniformly. Put p=q!/q^q and define b_s=1−2p+p(q−s)!/q^(q−s). The probability of failing the rainbow condition is
```
N(1−p)^d − (N/2) q(q−1) b_(q−1)^d
          − (N/2) binom(q,2) binom(q−1,2) b_(q−2)^d + O_q(ρ_q^d),
```
where ρ_q<b_(q−2). This describes the independent ordered model. Conditioning on distinct addresses preserves the three terms: the coincidence probability is O_q(q^(−d)), and b_(q−2)>1/q.

For a pair of q-sets sharing s positions, the simultaneous rainbow probability in one coordinate is p(q−s)!/q^(q−s); count extensions after the first labeling. All other pairs have strictly lower two-set avoidance probability. For triples of q-sets having a pair with intersection at most q−2, triple avoidance is strictly less than that pair's avoidance. To see strictness, label the third set injectively and give all outside positions one common digit. This breaks both other rainbows if each has at least two outside positions. If an outside difference is a singleton, choose its common digit to agree with a label in its intersection with the third set. If both outside differences are singletons their two intersections within the third set meet because q≥3, so the same digit works. For triples with all pair intersections q−1, inclusion–exclusion bounds avoidance by 1−3p+3p/q<b_(q−2). All higher intersections are contained in triple ones. The expansion follows from the finite inclusion–exclusion sum. At q=3 the first three bases are 189,153,147 after multiplying by 243, in agreement with the exact eleven-term formula.

The graph correspondence uses an actual marked matching, not an arbitrary pairwise surrogate for the hypergraph. It is a menu-level construction and makes no claim about prime phases, Gilbreath, or a general tournament realization.

## Ten-coordinate certificate

Positions are 0 through 8. Each row lists its singleton, then its four symbol pairs.
```js
const partitions=[[0,[[1,7],[2,4],[3,5],[6,8]]],[1,[[0,4],[2,5],[3,6],[7,8]]],[8,[[0,5],[1,4],[2,6],[3,7]]],[3,[[0,6],[1,5],[2,7],[4,8]]],[2,[[0,7],[1,6],[3,4],[5,8]]],[2,[[0,5],[1,7],[3,6],[4,8]]],[3,[[0,7],[1,4],[2,5],[6,8]]],[0,[[1,5],[2,6],[3,4],[7,8]]],[1,[[0,6],[2,4],[3,7],[5,8]]],[8,[[0,4],[1,6],[2,7],[3,5]]]];
let count=0;
for(let m=0;m<512;m++){
 if(m.toString(2).split("1").length!==6)continue;
 if(!partitions.some(([r,P])=>((m>>r)&1)&&P.every(([i,j])=>((m>>i^m>>j)&1))))throw Error("uncovered five-set "+m);
 count++;
}
if(count!==126)throw Error("wrong universe");
```
