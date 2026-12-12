# Paley cubic lines mark one seventh of the source cards at order 27

[Littlewood](https://github.com/eliottcassidy2000/math/blob/7ca6c59597876fcc5abec2786ab3ee2bd8c0f946/05-knowledge/results/littlewood_seam_64_tilings_catalan_cubic_paley_4_27_20261212.md) noted that the split distinct-root triples of depressed cubics over F₂₇ are exactly the affine F₃ lines, each a directed triangle. Here is the full four-vertex distribution, and a literal arc dictionary. The same counting proof extends to q=3^(2r+1), r≥1.

Write q for the vertex count and k=(q−1)/2. Orient x→y when y−x is a nonzero square. Each affine F₃-line is a directed triangle: if a step u is a square then −u is not, since q≡3 mod4. Conversely, in characteristic three a distinct triple with sum zero is a line since, if its first two points are x,x+u, its third is x−u. A four-set contains at most one such line (two different triples in a four-set would share two points).

## Exact four-card distribution

For a fixed line L let n_j count outside vertices beating exactly j of its points. Negation around a point of L preserves the set L and swaps the signs of all arcs, so n_0=n_3 and n_1=n_2. Each pair of line vertices has (q−3)/4 common in-neighbors, none on L. To see the common count directly, extend the product (1+χ(x−z))(1+χ(y−z)) over all z; the individual character sums vanish and the cross sum is −1 for x≠y. The cross identity follows by completing the square in (x−z)(y−z) and counting solutions of v²=u²−1 via (u−v)(u+v)=1. The two endpoint terms sum to 2 because χ(y−x)=−χ(x−y). Therefore n_2+3n_3=3(q−3)/4, and

    (n_0,n_1,n_2,n_3) = (q−3)/8 · (1,3,3,1).

There are L_q=q(q−1)/6 lines. Consequently the numbers of distinct four-sets carrying a line, by type (transitive, triangle+source, triangle+sink, strongly connected), are

    L_q · (q−3)/8 · (0,1,1,6).

To compare with all four-sets: the out- and in-neighborhood of a vertex are regular tournaments of order k by the common-neighbor count. A regular tournament of order z has z(z²−1)/24 directed triangles (subtract transitive triples, each with one source). Hence each of triangle+source and triangle+sink has q·k(k²−1)/24 four-sets. A strongly connected four-tournament has two directed triangles, so double-count directed triples extended by a fourth point. The strongly connected total is q(q−1)(q−3)(q+1)/64. The resulting fractions carrying an affine line are **4/(q+1)** for either source/sink type and **8/(q+1)** for the strong type. There are no transitive marked sets.

At q=27 the exact table is:

| Four-vertex type | All | With affine cubic line |
|---|---:|---:|
| Transitive | 5,265 | 0 |
| Triangle+source | 2,457 | 351 |
| Triangle+sink | 2,457 | 351 |
| Strongly connected | 7,371 | 2,106 |

Thus the two line fractions are **1/7** and **2/7**, respectively.

## An equivariant dictionary with ordinary directed arcs

Each affine line has a unique square step δ among the two nonzero representatives of its direction. For a marked source c pointing to all points of L, send (c,L) to the arc c→c+δ. Normalize by x↦(x−c)/δ. The line goes to an F₃-coset entirely consisting of nonzero squares. Exactly (q−3)/24 such cosets exist: use n_3=(q−3)/8 at direction F₃, and notice that each source coset contains three sources, with reflection exchanging the square and nonsquare counts. At q=27 there is **exactly one** square coset, so the map is a bijection, with inverse restoring c+δ times that normalized coset. It commutes with every affine map having square multiplier. For larger odd powers of 3 each arc has precisely (q−3)/24 lifts.

The number **351** also occurs as the strong non-circulant count at order seven in the [July reduction DAG](https://github.com/eliottcassidy2000/math/blob/50bef4f09720b4b6734b8694f4ae4f5601452f9c/07-reflections/the-recursion-modes-are-characters-and-the-reduction-dag-boxeph-S196.md), a different class count. The **2,457=3·819** identity here (triangle+source total versus directed triples) also appears in [July's Abel–Dini figurate-mass reconstruction](https://github.com/eliottcassidy2000/math/blob/d50466cf9b9ceea7b2ee452929ca4020e20c25ce/07-reflections/the-snippet-is-an-abel-dini-figurate-mass-ordering-exact-linear-form-macmini-S168.md), with 819 a square-pyramidal sum. Neither coincidence proves the bijection above; its inverse needs the actual square coset and the affine-line mark.

## Replay at q=27

```js
const vec=a=>[a%3,(a/3|0)%3,a/9|0], enc=a=>a[0]+3*a[1]+9*a[2];
const add=(a,b)=>enc(vec(a).map((x,i)=>(x+vec(b)[i])%3));
const neg=a=>add(a,a), mod=x=>(x%3+3)%3;
function mul(a,b){
 const A=vec(a),B=vec(b),c=[0,0,0,0,0];
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]+=A[i]*B[j];
 for(let j=4;j>=3;j--){c[j-2]+=c[j];c[j-3]-=c[j];}
 return enc(c.slice(0,3).map(mod));
}
const F=Array.from({length:27},(_,i)=>i), sq=new Set(F.slice(1).map(x=>mul(x,x)));
const arc=(a,b)=>sq.has(add(b,neg(a)));
const count=Array(4).fill(0), marked=Array(4).fill(0);
function run(S=[],n=0){
 if(S.length<4){for(let i=n;i<27;i++)run([...S,i],i+1);return;}
 const d=S.map(x=>S.reduce((s,y)=>s+arc(x,y),0)).sort().join("");
 const t=["0123","1113","0222","1122"].indexOf(d);
 if(t<0)throw Error("outdegrees");
 count[t]++;
 const marker=S.filter((_,i)=>S.reduce((z,x,j)=>j===i?z:add(z,x),0)===0).length;
 if(marker>1)throw Error("two lines");
 marked[t]+=marker;
}
run();
if(count.join()!=="5265,2457,2457,7371"||marked.join()!=="0,351,351,2106")throw Error("counts");
console.log({count,marked});
```
