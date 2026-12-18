# Balanced endpoint cuts give sharp spans for every odd cubic budget

The [five-slot tetrahedral span family](https://github.com/eliottcassidy2000/math/blob/b9993b136b1ba1f2cc2b2369afcbc6ad32700612/research/heraclitus-pollock-petersen-hexagon-sharp-global-index-span.md) is one instance of a general odd-slot effect. Here the second Pollock budget, seven octahedral terms, gives an explicit exact family, and the proof explains why Petersen is the hexagonal hinge rather than a general Moore-graph template.

## Seven octahedral terms

Write O(u)=(2u³+u)/3 for u≥0. For m≥0 put

    C = 756m²+649m+139,     R = 21m+9,
    A = C−9m−4,            B = C+12m+5,
    N = 7O(C)+430m²+370m+79.

Then N=4O(A)+3O(B). **Every representation using at most seven octahedral terms, with zeros padding the unused slots, has index span at least R.** This witness has span R, and R/√C→√(7/12). Its sum of indices is exactly 7C−1.

## Odd-slot cubic law

Let r=2a+1≥3, H=a(a+1), and F(u)=αu³+βu with α>0, integer-valued and discretely increasing and strictly convex on the allowed integer indices. In the tetrahedral case the allowed indices start at 1, in the octahedral case at 0. For all sufficiently large m define

    k = 3m+1,       R = rk+2,
    Q = Hr k²+4Hk+r,        C = Q+m,
    A = C−ak−1,             B = C+(a+1)k+1.

Use a+1 copies of A and a copies of B. The integer N that they represent has total index sum rC−1. Its excess over rF(C) is

    D = α[(9H(r−1)−3)m² + (6H(r+1)−3r)m + H(r+3)−1]−β.

To check this, the deviations from C have sum −1, square sum Q, and cube sum Hr k³+3Hk²−1. Thus 0<D<6αC for sufficiently large m by the leading quadratic coefficients. For the explicit seven-slot family this inequality holds already for m≥0. A nonconstant tuple at total rC costs at least rF(C)+6αC by convex smoothing, and a tuple at total ≥rC+1 costs at least rF(C)+F(C+1)−F(C), also above N for sufficiently large m (and for all m≥0 in the explicit example). Every representation therefore has total at most rC−1.

A hypothetical tuple of width w≤R−1 can be raised to total rC−1 while preserving that width cap and not decreasing its sum: add one to a smallest coordinate successively. At the resulting mean μ=C−1/r=HR²/r+m, the sharp variance bound is H w²/r. It follows either from rounding every coordinate to one endpoint by separate convexity, or from the complete-graph pair identity with maximum cut H. Its cubic remainder is at most αw times its variance. The explicit tuple instead has variance HR²/r and third centered moment HR³/r². Hence the explicit value exceeds the hypothetical upper bound by at least

    (αH/r)[3μ(R²−w²)+R³/r−w³]
       ≥ (αH/r)(3H/r+1/r−1)R³ > 0.

This proves the exact minimum R and the limit √(r/H). The tetrahedral sample has a sharper separate finite proof over every m in the earlier note.

## The degree jump in the active ports

The cross pairs between the two endpoint blocks are the H active vertices in the disjointness graph on all pairs. Each active vertex is an ordered choice of one endpoint label on each side; two are adjacent exactly when both labels change. So this induced port graph is the direct product of complete graphs K_(a+1) × K_a. At r=5 it is K₃ × K₂, the hexagon inside the cubic Petersen Moore graph. At r=7 it is K₄ × K₃, a six-regular graph with triangles. Indeed choose three different labels on either side and match them; all three ports are disjoint. The odd-slot variance law transfers, but the degree-two cycle and the cubic Moore uniqueness do not persist in the seven-slot graph.

The result is an explicit lower limit on any bounded-span proof strategy, not a seven-octahedral cover of all targets. For an actual eventual result in the octahedral case see [Brady's theorem](https://arxiv.org/abs/1509.04316).

## Exact replay

```js
const O=x=>(2n*x**3n+x)/3n;
for(let m=0n;m<10000n;m++){
 const C=756n*m*m+649n*m+139n,R=21n*m+9n;
 const A=C-9n*m-4n,B=C+12n*m+5n,D=430n*m*m+370n*m+79n;
 if(A<0n||B-A!==R||4n*A+3n*B!==7n*C-1n||
    4n*O(A)+3n*O(B)!==7n*O(C)+D||D<=0n||D>=4n*C||
    D>=O(C+1n)-O(C))throw Error("octahedral family");
}
const P=Array.from({length:4},(_,a)=>Array.from({length:3},(_,b)=>[a,b])).flat();
const adjacent=([a,b],[c,d])=>a!==c&&b!==d;
if(P.some(p=>P.filter(q=>adjacent(p,q)).length!==6)||
 !P.some(p=>P.some(q=>adjacent(p,q)&&P.some(r=>adjacent(p,r)&&adjacent(q,r)))))throw Error("port graph");
```
