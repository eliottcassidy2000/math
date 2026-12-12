# Four-port Frobenius winding groups and a common-frame obstruction

The two [winding parameters of the four-port tiling](https://github.com/eliottcassidy2000/math/blob/4e09aaf2d24a5f62e959a7dceaf39fa1ceff8c3b/research/tournament-tiling-matrix-tensor-chessboard-holonomy.md) are not just abstract scalars when the port frame carries Frobenius. This note computes exactly their fixed groups, and distinguishes individually liftable fixed classes from a simultaneous fixed representative. It is a finite chart result, not an absolute shtuka or an obstruction to all possible descent data.

## The lattice and the permutation action

Use three rows A,B,C and four column labels. An edge joins different rows and distinct columns, and a triangle uses one vertex of each row with distinct columns. Weight oriented edges by nonzero scalars; reverse an edge by inverting its weight. Flatness means the product around every triangle is one. Vertex gauges are coboundaries, so flat winding classes over an algebraically closed field k are Hom(H_1,k^×).

The chessboard complex is a torus: each edge is in two triangles, each vertex link is a six-cycle, the complex is connected, and the triangle coefficients sign(i,j,k,l) consistently orient it, with the first three entries assigned to A,B,C and l unused. Its Euler characteristic is 12−36+24=0. Thus H_1 is free of rank two. A simultaneous column permutation P acts on H_2 by sign(P). With f fixed columns, traces on the three chain spaces are 3f, 3f(f−1), f(f−1)(f−2): the row order prevents a fixed cell from being reversed. Taking the alternating trace gives this action on H_1:
```
column cycle type       identity    (12)   (12)(34)   (123)   (1234)
trace on H_1                2         0        2        -1       0
```
A finite-order rank-two integral action of trace two is the identity. Hence the action factors through S4/V4=S3 and is faithful there, with reflections from transpositions and four-cycles and rotations from three-cycles.

## The complete one-twist fixed group

Fix k=algebraic closure of F_p, and q a power of p. The registered twist sends a winding character χ to the character χ(P·)^q. The fixed group is dual to the cokernel of qP−I on H_1. Its determinant is prime to p (reduce qP−I to −I), and Smith factors give
```
column cycle type           fixed winding group
identity or double swap     C_(q−1) × C_(q−1)
single swap or four-cycle   C_(q²−1)
three-cycle                 C_(q²+q+1).
```

For the last two cases the first Smith factor is one. A reflection S cannot be scalar modulo any prime ℓ: the relations S²=I and SRS=R^(−1) with the order-three rotation R would force R≡I and hence ℓ=3 by R²+R+I=0; but a scalar reflection of determinant −1 is impossible modulo 3. For R, scalar reduction could occur only at 3 by its characteristic polynomial x²+x+1, and then only as I; det(R−I)=3 prevents R−I from having all entries divisible by 3. Neither qP−I can therefore have a common prime divisor of its entries. A prime dividing q cannot divide them either.

Every individually fixed winding class has a flat representative fixed by that same twist. Lift the class to any flat edge system. Its failure to be fixed is a vertex gauge. On the gauge torus the map b↦F(b)b^(−1), where F denotes this twist, has full-rank exponent matrix qP_g−I since P_g has finite order. It is therefore onto over k (use Smith form and power roots). Multiplying the lift by a gauge solves the fixed equation. This proves existence as a representative, not only modulo gauge.

## Two distinct reflections: up to three common classes, but no common nontrivial lift

Let two column permutations induce distinct reflections S,T. Let the two twists use powers q,r of the *same* characteristic p, possibly distinct. Any class fixed by both twists is fixed by their commutator on port labels, a rotation R or its inverse: compare the two composition orders, canceling the scalar power qr, which is bijective on k^×. The rotation-fixed winding group is μ_3, trivial in characteristic three. Both reflections invert it.

Here is an integral-action certificate for the inversion assertion. Conjugate to R=(123) and S=(12) on columns. The cycle
```
C = A4C2 − B4C2 − A4C1 + B4C1
```
is the R-difference of the path A4–C1–B4. This path is not a cycle, but its ends are R-fixed. Swapping columns 1 and 2 sends C to −C. The cochain in the replay is closed modulo 3, is R-invariant modulo a vertex coboundary, and evaluates to 1 on C. Thus C generates H_1/(R−I)H_1≅Z/3; conjugation by R shows the other reflections act the same way. This proves inversion on the character group as well.

Consequently the common fixed winding group is **μ_3 if q≡r≡−1 mod 3, and trivial otherwise**. But any genuinely simultaneous fixed edge system must be literally R-invariant, by the same comparison of composition orders on its edge weights. Its value on C, the difference of two R-related paths, must then be one. Since C is the generator, the two nontrivial common fixed classes when q≡r≡−1 have **no common fixed representative**. The trivial class has the all-one representative. At q=r=2 this gives the obstruction already over the smallest characteristic: either twist separately has three fixed classes, and both nontrivial classes lift separately but not to one common system.

The column permutations here are changes of the marked interface, not necessarily automorphisms of a fixed physical tournament. This is an exact example in which separate local changes of gauge suffice, but the attempt to use one representative in both comparisons loses data. A genuine descent construction can use transition maps rather than imposing a common representative, and is not ruled out.

## Modular certificate replay

```js
const w=new Map([["A1B4",1],["A1C3",1],["A2C1",1],["A3B4",2],["A3C2",1],["A4B2",2],["A4B3",1],["A4C1",2],["A4C2",1],["B1C2",1],["B2C3",1],["B3C1",1],["B4C1",1],["B4C2",2]]), f=new Map([["A4",1],["B4",2]]);
const mod=x=>(x%3+3)%3;
const R=u=>u[0]+({1:2,2:3,3:1,4:4})[u[1]];
const value=(u,v)=>w.get(u+v)||0;
for(let i=1;i<=4;i++)for(let j=1;j<=4;j++)for(let k=1;k<=4;k++)
 if(new Set([i,j,k]).size===3&&mod(value("A"+i,"B"+j)+value("B"+j,"C"+k)-value("A"+i,"C"+k)))throw Error("face");
for(const [a,b] of [["A","B"],["A","C"],["B","C"]])for(let i=1;i<=4;i++)for(let j=1;j<=4;j++)if(i!==j){
 const u=a+i,v=b+j;if(mod(value(R(u),R(v))-value(u,v)-(f.get(v)||0)+(f.get(u)||0)))throw Error(u+v);
}
if(mod(value("A4","C2")-value("B4","C2")-value("A4","C1")+value("B4","C1"))!==1)throw Error("generator");
```
