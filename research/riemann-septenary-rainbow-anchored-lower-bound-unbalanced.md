# Seven-symbol anchored rainbow width is at least 38 even without balanced coordinates

For thirteen menus on seven symbols, assume one common seven-subset is rainbow in every coordinate. The anchored width lies between **38 and 49**, allowing arbitrary repeated digits outside the anchor. This strengthens the scope of the [independent 38–49 matching-coordinate bracket](https://github.com/eliottcassidy2000/math/blob/36a7319aaf0a4e500c4073c4984a414bc9d6e424/research/weil-septenary-anchored-rainbow-38-to-49.md), whose lower bound requires balanced matchings. If width 38 is attainable, **at most three coordinates can be unbalanced**.

## Fix a target pair, not a single target digit

Name the symbols in each coordinate according to the seven rainbow anchor positions. The other six positions map to these seven values with no injectivity requirement. To cover the menu that replaces three anchor positions D by three nonanchor positions I, at least one coordinate must send the three positions I bijectively onto D.

Fix a pair E of target values. Put a nonnegative integer weight w_uv on each edge of the six nonanchor positions, counting the coordinates in which positions u,v carry exactly the two distinct values of E. On any source triangle I, the sum of its three edge weights is at least **5**: the desired target triples E∪{t} have five different third values, and each coordinate can deliver only one. Thus each fixed E demands a weighted K6 with every triangle sum at least 5.

Such an integer weighting has total at least **27**. Indeed every K4 has weight ≥10 and every K5 has weight ≥17 by averaging its triangles. If the K6 weight W≤25, averaging over K5 gives W≥ceil(6·17/4)=26, impossible. If W=26, all vertex degrees are ≤9 because removing any vertex leaves ≥17. They therefore are (9,9,9,9,9,7) or (9,9,9,9,8,8). Removing two degree-nine vertices leaves a K4 of weight ≥10, so each edge between degree-nine vertices has weight ≥2. In the first degree pattern, the five high vertices contribute at least 20 internally and the sixth contributes another 7, contradiction.

In the other pattern, let u be the edge joining the two degree-eight vertices and let H be the weight among the four high ones. Since their two lower neighbors have degree 8, W=26 gives H=10+u; also H≥12. Sum the six triangle inequalities for one lower vertex and two higher vertices: H+3(8−u)≥30, hence 10+u≥6+3u, so u≤2. Thus u=2, H=12 and all six high-high weights are 2. But now the four weights from a lower vertex to the higher ones have total 6 and every pair must sum to at least 3. They must total at least 7: the second-smallest is ≥2, and the two smallest sum to ≥3. Contradiction. The weighted K6 bound itself is attained by weight 1 on a perfect matching and 2 on the other edges.

Sum the bound over the 21 target pairs. Each coordinate can supply at most 15 edge occurrences, so d≥ceil(21·27/15)=38. At d=38 the spare capacity is only 3. A coordinate repeating a value among the six nonanchor positions loses at least one of its 15 edges, proving the structural statement about the unbalanced coordinates.

## A checked 49-coordinate matching construction

Take two copies of Z/7 and use the seven output translates of each base permutation listed below. Mark any one auxiliary vertex in the second copy. This gives an anchored family. Any cut amounts to sending a subset of the first copy to a specified subset of the second of the same size; complementation reduces the size to ≤3. The replay checks all 1,716 subset transports including the empty one:
```js
const P=[[0,3,1,2,6,4,5],[0,5,6,3,4,2,1],[0,6,3,2,4,1,5],
 [0,5,3,1,2,6,4],[0,3,1,6,4,2,5],[0,3,4,2,5,6,1],[0,1,5,6,2,3,4]];
const full=P.flatMap(p=>Array.from({length:7},(_,c)=>p.map(x=>(x+c)%7)));
let n=0;
for(let A=0;A<128;A++){
 const k=A.toString(2).split('1').length-1;if(k>3)continue;
 const out=new Set(full.map(p=>p.reduce((s,x,i)=>A>>i&1?s|(1<<x):s,0)));
 if(out.size!==[1,7,21,35][k])throw Error('missing transport');
 n+=out.size;
}
if(n!==1716)throw Error('coverage');
```
The [five-symbol affine construction](https://github.com/eliottcassidy2000/math/blob/38537cc17a44fc873c88719cbadee582173ebfdc/research/quinary-rainbow-affine-ten-classification.md) uses only two unsigned difference classes; triple transports at seven require a richer family. This is a menu-covering result, not a claim of prime-phase realization.
