# Heisenberg comparison: 31 pairs without literal addresses, 75 with them all

[Hadamard's 75-point span](https://github.com/eliottcassidy2000/math/blob/95712e294b70d1a3608303269c4671e7fc78cd50/research/hadamard-hodge-heisenberg-marked-span-and-quotient.md) requires all 27 literal equal-address pairs. If a comparison need only project onto both 27-point unit charts, its exact minimum size is **31**, with no renaming of the acting group. There is also a complete finite price curve for keeping any number of literal addresses. The largest common equivariant quotient without the literal-address constraint has **23 points**, versus Hadamard's 11. A smallest comparison is the fiber product over one optimal 23-point quotient.

Let \(X,Y\) be the two unit charts and \(G\) the same named ambient Heisenberg group. Use [Weil's shear coordinates](https://github.com/eliottcassidy2000/math/blob/ba344007115c862905f63ffd7c56d59a8407d4b1/research/weil-hodge-heisenberg-mark-change-six-clock-and-paley-pair-bases.md): the first chart uses parameters \((b,C,A)\) and the second uses \((b,-C-b,-A+b+C+b^2)\). Each chart splits into two nine-point orbits, two three-point orbits, and three fixed points.

## An explicit reordered comparison

On either of the nine-point orbits \(x\ne0\), an equivariant bijection from the first to the second chart is
\[
 (x,y,z)\longmapsto (x,\ y+x,\ 2z+y^2/x).
\]
This follows directly by substitution in the two shear actions. None of its pairs is literal, because it moves \(y\) by \(x\). It contributes 18 pairs across the two large orbits.

At \(x=0,y\ne0\) the two three-point orbit stabilizers are different normal hyperplanes, \(\{C=0\}\) and \(\{C+b=0\}\). Consequently the three-point orbits from opposite charts cannot be equivariantly identified. Instead pair each three-point orbit in the first chart with a different fixed point in the second, and vice versa. Pair the remaining fixed point on each side. This contributes \(2\cdot3+2\cdot3+1=13\) pairs and attains 31. Equivalently collapse the four three-point orbits to singleton quotient points and match them with the opposite fixed points before taking the fiber product.

This common quotient is maximal in cardinality. If a nine-point orbit collapses, the corresponding chart loses at least six points, so a quotient has at most 21. If neither collapses on either side, these two nine-point orbits must match across charts. The three-point orbits cannot match across charts by their stabilizers, so both collapse, leaving at most five more quotient points. This proves 23.

## Exact price curve for literal addresses

For \(d=0,1,\ldots,27\), the least size of a \(G\)-invariant relation in \(X\times Y\) that surjects onto both charts and contains **at least** \(d\) literal pairs is, in order:


    31, 31, 32, 33, 35, 35, 36, 39, 39, 39, 49, 50, 51, 53, 53, 54, 57, 57, 57, 67, 68, 69, 71, 71, 72, 75, 75, 75

In particular the best 31-point relation can keep one literal address but not two. Keeping all three fixed addresses costs 33. Keeping at least ten literal pairs costs 49. These are not estimated trade-offs: the product has exactly 65 disjoint \(G\)-orbits. Each one has an exact size, a 14-bit mask indicating the marginal orbits it covers, and a number of literal pairs it contains. A relation is a union of product orbits, so it is a 0–1 optimization on these 65 items. This also supplies the lower bound of 31 for general equivariant surjective spans, since any such span maps onto its image relation.

## Integer replay

The following is executable JS. Marginal orbit labels are ordered as two large orbits, two medium orbits, and three fixed points. Descending masks and descending literal counts prevent reusing a product orbit.

```js
const m=x=>(x%3+3)%3;
const V=Array.from({length:27},(_,i)=>[i%3,Math.floor(i/3)%3,Math.floor(i/9)]);
const T=([b,C,A])=>[b,m(-C-b),m(-A+b+C+b*b)];
const act=([b,C,A],[x,y,z])=>x+3*m(y+b*x)+9*m(z+A*x+C*y);
const orb=([x,y,z])=>x?x-1:y?y+1:z+4;
const seen=new Set(), rows=[];
for(let p=0;p<729;p++) if(!seen.has(p)){
  const i=Math.floor(p/27),j=p%27;
  const S=new Set(V.map(g=>27*act(g,V[i])+act(T(g),V[j])));
  for(const t of S) seen.add(t);
  const mask=(1<<orb(V[i]))|(1<<(7+orb(V[j])));
  const d=[...S].filter(t=>t%27===Math.floor(t/27)).length;
  rows.push([mask,d,S.size]);
}
if(rows.length!==65) throw Error("product orbit count");
const L=28,M=1<<14,dp=new Uint16Array(L*M).fill(999);
dp[0]=0;
for(const [mask,d,c] of rows)
  for(let q=M-1;q>=0;q--) for(let j=L-1-d;j>=0;j--){
    const dst=(q|mask)*L+j+d;
    dp[dst]=Math.min(dp[dst],dp[q*L+j]+c);
  }
const ans=[...dp.slice((M-1)*L)];
for(let i=L-2;i>=0;i--) ans[i]=Math.min(ans[i],ans[i+1]);
if(ans.join(",")!=="31,31,32,33,35,35,36,39,39,39,49,50,51,53,53,54,57,57,57,67,68,69,71,71,72,75,75,75") throw Error("frontier");
```

The 75-to-31 saving changes what is marked, not the named acting group. The calculation does not identify either unit chart with the Paley tournament action or with geometric cycles.
