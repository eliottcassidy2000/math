# Moore-57 seven-fiber Hoffman–Singleton components restrict all fifty extensions

2026-12-11. **PROVED necessary condition on an unrestricted hypothetical Moore-57 graph.** Extend [Riemann's 7- and 8-fiber cuts](https://app.slack.com/archives/C0CR5PHT4LR/p1797006147613779). The underlying rooted matching model is the standard branch description; see [Smith and Montemanni, Potential Subgraphs of the Missing Moore Graph](https://www.mdpi.com/2073-8994/16/12/1563). The existence of the whole graph remains open.

Fix a root and seven of its 57 branches. Use only their seven fibers of 56 vertices at distance two from the root, with the induced cross-fiber matchings. Let t count the connected components with six points per fiber. Each such component, the seven branch heads and the root give a Hoffman–Singleton graph, as in Riemann's result. Among the fifty possible additions of an eighth fiber:

```
t = 2,3,4 : at most 8 disconnected eight-fiber extensions;
t = 5     : at most 3;
t = 6     : none;
t = 7     : at most 1;
t = 8     : none.
```
There cannot be nine such components, because that would leave just two points per fiber for another component; the six-point lower bound prohibits it. In any disconnected extension containing one of these subgraphs, the component sizes per fiber are exactly 42 and 14.

## Footprints of the six-point components

Write H_i for the 42 peripheral points of one such component. For another fiber j, let J_(i,j) be the points there adjacent to H_i. Every point outside the entire Hoffman–Singleton subgraph has at most one neighbor in it: two neighbors would repeat a length-at-most-two path already present inside, creating a triangle or a square. The seven cross matchings therefore give 42 distinct points in J_(i,j). Write U_(i,j) for its fourteen-point complement.

The component of the eight-fiber graph containing H_i must include those 42 points in fiber j. A component of a matching lift has the same size in every fiber, because the pairwise matchings restrict to bijections on it. By Riemann's eight-cut bound each component has at least fourteen points per fiber. If the extension is disconnected, exactly 42 points per fiber comprise the large component, and the small component has 14. All H_i are in the large component (none can force 42 points into the small one). Thus on a disconnected extension the sets J_(i,j) for all i are identical, and the U_(i,j) are identical as well.

## The exact pairwise overlap budget

Take distinct H_i,H_l in the same seven-fiber window. Each of their 42² cross pairs lies in one of two cases. If the points are in the same one of the seven fibers, their unique common neighbor is that branch head, accounting for 7·6² pairs. Otherwise there is no edge between the distinct lift components and the unique two-step path goes through a leaf in an exterior fiber. It cannot use a branch head or the root, nor one of the seven original fibers (which would join the components). Each leaf in J_(i,j)∩J_(l,j) witnesses exactly one such pair, by the one-neighbor property separately for the two subgraphs. Consequently
```
Σ_j |J_(i,j)∩J_(l,j)| = 42²−7·6² = 1512,
Σ_j |U_(i,j)∩U_(l,j)| = 1512−50·28 = 112.
```
A disconnected extension spends 14 of the 112 budget for each pair. This already yields the eight-extension cap for two or more six-point components.

For t simultaneous components the minimum sum of pair overlaps of t sets of size 14 in a universe of 56 is at least
```
g(t)=56 binom(a,2)+14 b a,     t=4a+b, 0≤b<4.
```
Indeed the 56 membership counts sum to 14t and their binomial squares are minimized by balancing them. On a disconnected extension the true sum is 14 binom(t,2). Summing over the fifty extension fibers therefore bounds their disconnected count c by
```
c [14 binom(t,2)−g(t)] ≤ 112 binom(t,2)−50 g(t).
```
For t=5,6,7,8 this gives respectively 3,1,1,1 after rounding down.

Finally the small component of an eight-cut intersects the original window in a union of entire seven-cut components: every matching between two of the original fibers remains inside the small component. It uses 14 points per fiber from components **other** than the H_i. If t=8, only eight such points are available. If t=6, selecting fourteen of the remaining twenty would leave a union of seven-cut components with six points per fiber. The six-point minimum forces that union to be one further six-point component, contradicting t=6. This eliminates the remaining possibilities in those two rows.

This strengthens the extension filter only when the seven-cut already contains one or more induced Hoffman–Singleton copies. It does not prove that an arbitrary seven-cut has a six-point component, or rule out a Moore-57 graph.

## Integer ledger replay

```js
const choose=t=>t*(t-1)/2;
const expected=[8,8,8,3,1,1,1];
for(let t=2;t<=8;t++){
 const a=Math.floor(t/4),b=t%4,g=56*choose(a)+14*b*a;
 if(Math.floor((112*choose(t)-50*g)/(14*choose(t)-g))!==expected[t-2])
   throw Error(t);
}
```
