# Hidden-color Ferrers observation costs 17–24 reads in Hoffman–Singleton

The [imposed pin optimum is six](https://github.com/eliottcassidy2000/math/blob/4395e030d2fc659c5190bf8a02b946d8abfb22e2/research/moore-seven-hoffman-singleton-ferrers-exact-six-pin-repair.md). When colors are instead revealed by queries, the worst-case optimum is the same for adaptive and fixed queries and lies in **[17,24]**. This improves the [13 unchanged pins obstruction](https://github.com/eliottcassidy2000/math/blob/95c15bdc4eb30b5f6d4f8bfce3394c5f0ee8ae95/research/hoffman-singleton-thirteen-unchanged-pins-leave-hexagons.md). It is about the 50-slot conflict guard, not the geometric sextic.

## The all-unchanged branch is a minimax equivalence

Let τ be the smallest size of a vertex set meeting every induced cycle of length divisible by three in the initial guard graph. The [hereditary sheet balance criterion](https://github.com/eliottcassidy2000/math/blob/372b5e2302452fd86cab0cd68c2914bd5361da43/research/ferrers-sheet-balance-from-cycle-and-feedback-guards.md) requires exactly that no such cycle survives. Any adaptive procedure on the legal all-unchanged color word reveals one deletion per query, so it needs at least τ. Querying a fixed minimum transversal always suffices: a queried unchanged vertex is deleted, and a queried moved vertex deletes its closed neighborhood. If an earlier move already fixes a later site's status, no query there is needed. In each case all chosen sites are absent in the residual induced graph. Thus minimax observation equals τ on every guard graph, including any residual after known legal pins. It need not equal the expected adaptive cost.

## Analytic lower bound using three-edge paths

In a simple graph of girth at least five, a six-cycle is necessarily induced. If there is no six-cycle, each unordered pair of distinct endpoints supports at most one simple three-edge path. Two such paths with disjoint interiors would make a six-cycle; common internal vertices give a four-cycle or a triangle. No adjacent endpoint pair supports one. For r vertices, e edges and mean degree D=2e/r, this gives the necessary inequality
```
r ≥ 1 + D[1+(D−1)²],   whenever D>2.
```
Indeed one may peel vertices of degree at most one: the remaining graph is nonempty, its mean degree does not decrease, and its order does not increase. For the peeled graph the number of unoriented three-edge paths is the sum of (d_u−1)(d_v−1) over edges uv. By AM–GM this is at least e exp((1/e)∑_v d_v log(d_v−1)), which by convexity of x log(x−1) for x≥2 is at least e(D−1)². It is also at most binom(r,2)−e. Combining and dividing by e proves the inequality; replacing peeled order and degree by original ones only weakens it.

Let A be Hoffman–Singleton's adjacency matrix. The unique common-neighbor law gives A²=6I−A+J and hence the smallest eigenvalue is at least −3. For sixteen unchanged pins T, the indicator decomposed along the constant vector gives
```
2e(T) ≥ 7·16²/50 − 3(16−16²/50) = 3.2.
```
So e(T)≥2. The remaining 34 vertices have 175−7·16+e(T)≥65 edges. With D≥65/17 the six-cycle-free bound needs r≥35.3059…, impossible. Smaller deletion sets can be extended to sixteen, so at least 17 reads are required.

## A fixed 24-read board, exact among one-shore constructions

Use the pentagon–pentagram labels P_(a,b), Q_(c,d), with five rows on each shore; P edges change b by ±1, Q edges change d by ±2, and the cross edge condition is d=b+ac over F₅. Keep all 25 P vertices and a single Q vertex, querying the other 24 Q vertices. In the all-unchanged outcome the whole residual graph is five induced pentagons attached to the Q vertex by one bridge each. Every cycle is a pentagon. Moves can only delete more vertices, so this bank is valid for every color word.

Keeping all P vertices and **any two** Q vertices necessarily leaves a hexagon:
- In the same Q row, adjacent Q vertices have P neighbors at distance two in every P pentagon. A three-edge arc of a P pentagon, two cross edges and the Q edge close a hexagon.
- In the same Q row, nonadjacent Q vertices have adjacent P neighbors in every P pentagon. Two different P rows each give a three-edge path between the Q vertices.
- In different Q rows, the P endpoints coincide in one row and differ by ±2 in two other rows. Combine the two-edge path through the common neighbor with a four-edge path through one of the latter rows.

These hexagons are induced by girth five. Thus 24 is sharp among deletion banks retaining a full shore (with P and Q interchangeable by renaming and rescaling coordinates). A better global upper bound must read on both shores. Do not infer balance just from eliminating hexagons: some residuals contain longer forbidden cycles.

## A false 22-read candidate that passes the hexagon and nonagon tests

With P numbered 5a+b and Q numbered 25+5c+d, keep
```
0, 2, 6, 7, 9, 11, 12, 15, 17, 19, 22, 23, 24, 25, 26, 28, 30, 31, 34, 37, 38, 39, 41, 42, 43, 46, 47, 48
```
The residual induced graph has no 6- or 9-cycle, but has 100 induced 12-cycles and 36 induced 18-cycles, with no other induced 3-divisible cycles. In particular 11–26–28–25–15–19–46–48–22–31–34–12–11 witnesses failure of lasting balance. Thus a search for a better bank must use more than the first two forbidden lengths. Replay: every induced cycle is a chordless path extending from its least vertex until the closing edge, and comparing the first and last neighbors counts each orientation pair once.

```js
const n=50,B=Array.from({length:n},(_,i)=>1n<<BigInt(i)),A=Array(n).fill(0n);
function plus(i,j){A[i]|=B[j];A[j]|=B[i]}
for(let a=0;a<5;a++)for(let b=0;b<5;b++){plus(5*a+b,5*a+(b+1)%5);plus(25+5*a+b,25+5*a+(b+2)%5);for(let c=0;c<5;c++)plus(5*a+b,25+5*c+(b+a*c)%5)}
const nb=A.map(m=>B.flatMap((b,i)=>m&b?[i]:[]));
const keep=[0,2,6,7,9,11,12,15,17,19,22,23,24,25,26,28,30,31,34,37,38,39,41,42,43,46,47,48], ok=new Set(keep), hist={};
for(const s of keep) walk([s],B[s]);
function walk(path,used){
 const s=path[0],v=path.at(-1);
 for(const u of nb[v]){
  if(u<=s||!ok.has(u)||(used&B[u]))continue;
  const meet=A[u]&used&~B[v];
  if(meet===B[s]&&path.length>=4){
   const l=path.length+1;
   if(l%3===0&&path[1]<u)hist[l]=(hist[l]??0)+1;
  }else if(!meet)walk([...path,u],used|B[u]);
 }
}
if(JSON.stringify(hist)!=='{"12":100,"18":36}')throw Error(JSON.stringify(hist));
```

## Later exact census

The initial 17–24 bracket has been superseded by two [affine-reduced](https://github.com/eliottcassidy2000/math/blob/62251a5dee350f563cc9ea2818bce1aaa83332f1/research/ramanujan_hoffman_singleton_exact_twenty_four_observed_reads.md) and [independent](https://github.com/eliottcassidy2000/math/blob/70f635af1a69c298b63dafaa00754fa5495deca8/research/hoffman-singleton-ferrers-observer-exact-twenty-four.md) repository censuses reporting the exact optimum 24. The one-shore proof and false 22-read fixture above remain useful independent checks; only the numerical bracket is superseded.
