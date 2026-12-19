# Corrected small-triangle bound for competitive eleven-column frames

**Correction (December 19):** the incumbent is **179,192,721,899,520,000,000**, not 179,192,721,899,520,000. The earlier seven-anchor assertion used the smaller number and is withdrawn. The unrestricted optimum remains open. The corrected counts below force a triangle of product **at most 10**, giving **twelve** anchor types. Only eight of those types occur in the incumbent, so this does not reduce the unrestricted problem to the eight-replacement neighborhood.

## First projective digits at 2, 5 and 7

The incumbent product is 790,091,366,400,000 × 226,800. In any eleven-column frame with product P at most this number, the product of the 165 triangle products is P⁹. For prime p, a triangle product divisible by p is a triple with two columns sharing the first projective digit. The number with no collision is the third elementary symmetric function of the p+1 class sizes. It is maximized by making sizes as equal as possible: balancing a pair preserves their sum and increases their product, and the coefficient of that product is the sum of the other sizes. Thus at least 117, 45, and 27 triangle products are divisible by 2, 5, and 7, respectively (balanced first-digit sizes 4,4,3; 2,2,2,2,2,1; and 2,2,2,1,1,1,1,1).

Suppose all triangle products are at least 11. Select exactly 45 triangles divisible by 5 and 27 divisible by 7; let j be their overlap. The corresponding product lower bounds are 15, 14 and 35 for the exclusive and shared classes. Among triangles outside their union there are at least 117−(72−j)=45+j even triangles, each costing at least 12. All remaining triangles cost at least 11. Consequently
```
P^9 ≥ 15^(45−j) 14^(27−j) 35^j · 12^(45+j) 11^48
    ≥ 15^45 14^27 12^45 11^48
    > (790091366400000 × 226800)^9.
```
The second inequality holds since 35·12/(15·14)=2. The last inequality is exactly checkable with integers. Contradiction.

## List of anchor types

A primitive triple of product at most 10 has a unit pair. Otherwise every factor is at least 2 and the only possible multiset is (2,2,2). Normalize one primitive column to e₁ and the next to (1,2). The third can be signed to have y=2, and |2−2x|=2 forces x even, contradicting primitivity. Normalize a unit pair instead to e₁,e₂. The third vector is, up to the available signs and interchange, (a,b) with 1≤a≤b, gcd(a,b)=1 and ab≤10. This gives (1,k) for k=1,...,10 and (2,3),(2,5). The incumbent contains exactly the first six unit types and the two mixed types. The four missing anchor types are (1,7),(1,8),(1,9),(1,10).

```js
const P0=790091366400000n*226800n;
if(15n**45n*14n**27n*12n**45n*11n**48n<=P0**9n)throw "triangle bound";
const W=[[1,0],[0,1],[1,1],[1,-1],[1,2],[1,-2],[2,1],[2,-1],[1,3],[2,3],[1,4]];
const det=([x,y],[z,w])=>Math.abs(x*w-y*z);
const seen=new Set();
for(let a=0;a<11;a++)for(let b=a+1;b<11;b++)for(let c=b+1;c<11;c++){
 const x=[det(W[a],W[b]),det(W[a],W[c]),det(W[b],W[c])].sort((a,b)=>a-b);
 if(x.reduce((p,z)=>p*z,1)<=10)seen.add(x.join());
}
if([...seen].sort().join("|")!=="1,1,1|1,1,2|1,1,3|1,1,4|1,1,5|1,1,6|1,2,3|1,2,5")throw seen;
```

The [seven-replacement certificate](./absolute-shtuka-projective-eleven-seven-column-stability.md) does not by itself exclude any of the twelve anchor types; it excludes a better frame after four incumbent directions are retained in one chart. The corrected bound only forces a small primitive triangle, and four of the twelve possible types need not admit even a three-direction match with the incumbent. The [first projective digit counts](./absolute-shtuka-rank-two-minor-valuation-ferrers-tree.md) and [nonunit product certificate](./absolute-shtuka-projective-global-product-hnf-certificate.md) provide the separate inputs. No global eleven-column minimum is claimed.
