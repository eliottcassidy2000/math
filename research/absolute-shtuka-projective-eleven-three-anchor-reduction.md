# Any competitive eleven-column frame already overlaps the incumbent in three directions

[Euler's seven-replacement certificate](./absolute-shtuka-projective-eleven-seven-column-stability.md) implies that a better eleven-column frame can overlap the incumbent in at most three directions after any integral unimodular change. A matching **lower bound of three** follows from just the first projective splits at 2 and 3. More concretely, the unrestricted problem below the incumbent product reduces to seven primitive three-direction anchor types, all already appearing in the incumbent. This gives a complete eight-replacement reduction, not an eight-replacement exclusion.

## First projective splits force a small triangle

Let P≤P₀=179192721899520000 be the product of the 55 pair determinants, all nonzero. A triangle's product means the product of its three absolute determinants. Multiplying triangle products over the 165 triples gives P⁹, since each pair occurs in exactly nine triples.

At p=2, primitive columns split into three first-digit classes. At most 4·4·3=48 triples can use three different classes, so at least **117** triangles have even product. At p=3, the analogous three-distinct-class count over four classes is at most 3³+3·3·3·2=81, since the class sizes maximizing the third elementary symmetric sum are 3,3,3,2. For the last assertion, averaging any two class sizes whose difference is at least two increases the expression: the coefficient of their product is the sum of the other class sizes, nonnegative. Thus at least **84** triangles have product divisible by 3.

Suppose no triangle product is ≤6. Choose exactly 117 of the even triangles and 84 of the divisible-by-3 triangles. Let the overlap size be j≥117+84−165=36. The triangle products are at least 8 on the first set alone, 9 on the second alone, 12 on both, and 7 elsewhere. Thus
```
P^9 ≥ 8^(117−j)·9^(84−j)·12^j·7^(j−36)
    ≥ 8^81·9^48·12^36 > P₀^9.
```
The second step uses 12·7>8·9, and the last is an exact integer comparison. Contradiction. In particular a competitive frame has a triple of product at most 6, stronger than the bound 8 obtained by the geometric mean alone.

## Exactly seven anchor types

A triple of product ≤6 has a unit pair, since three nonunit factors would give ≥8. Normalize that pair to the coordinate basis, normalize signs, and swap coordinates when needed. The remaining primitive vector is (a,b) with 1≤a≤b, gcd(a,b)=1 and ab≤6. The seven possibilities are (1,k), k=1,...,6, and (2,3). For each type the multiset of the three absolute determinants determines the type, since the two non-anchor pairs supply a,b. This gives the exact list
```
(1,1,k) for k=1,...,6;    (1,2,3).
```
All seven occur in the eleven-column incumbent. Explicit checks:
```js
const P0=179192721899520000n;
if(8n**81n*9n**48n*12n**36n<=P0**9n)throw "triangle bound";
const W=[[1,0],[0,1],[1,1],[1,-1],[1,2],[1,-2],[2,1],[2,-1],[1,3],[2,3],[1,4]];
const det=([x,y],[z,w])=>Math.abs(x*w-y*z);
const seen=new Set();
for(let a=0;a<W.length;a++)for(let b=a+1;b<W.length;b++)for(let c=b+1;c<W.length;c++){
 const x=[det(W[a],W[b]),det(W[a],W[c]),det(W[b],W[c])].sort((x,y)=>x-y);
 if(x[0]*x[1]*x[2]<=6)seen.add(x.join());
}
if(seen.size!==7||!seen.has("1,2,3")||Array.from({length:6},(_,i)=>i+1).some(i=>!seen.has("1,1,"+i)))throw seen;
```
Thus apply an integral change of basis to the small triple so it matches a named triple in the incumbent. Every competitive frame lies inside an eight-replacement neighborhood **in some chart**. The earlier seven-replacement theorem then means an improvement has exactly three common directions in any such overlap-maximizing chart. Alternatively search the seven anchor types once each, using the [nonunit chart and deletion cap](./absolute-shtuka-projective-global-product-hnf-certificate.md) or the [nearest-slope candidate bound](./absolute-shtuka-projective-eleven-five-column-stability.md). A certificate excluding smaller products in these seven cases would prove the unrestricted optimum.

The projection count is from [Euler's projective-prefix Ferrers tree](./absolute-shtuka-rank-two-minor-valuation-ferrers-tree.md). The [actual prime conflict clique](./gilbreath-width-seven-four-tag-wrong-sign-and-fresh-lie.md) similarly turns a small marked motif into an obstruction, but there it prices alphabet size. The [Plücker quota obstruction](./absolute-shtuka-rank-two-synchronized-quota-plucker-obstruction.md) illustrates the difference between separately balancing small-prime reports and meeting one multiplication constraint on all original columns. This is a finite global determinant problem, not an arithmetic height theorem.
