# The 3–4–5 Pollock trade grows to sharp FCC and BCC box shells

**Three exact families of positive representations.** The old [Pythagorean hinge](../05-knowledge/results/pollock_hadwiger_pythagorean_hinge_20261129/README.md) exchanges a hypotenuse offset for the legs at a common tetrahedral center. The [FCC/BCC chart](https://github.com/eliottcassidy2000/math/blob/e0a5bd7a33d1563ab54ae448291268bc17f85b20/research/pollock-octahedral-solid-parity-exact-paired-shells.md) does the same at a common octahedral center with three offsets. Here the exchange lets an offset system that fails the **positive-index box** be replaced by one inside it. The rhombic dodecahedron and truncated octahedron enter as the Voronoi cells of the FCC and BCC lattices, respectively. The box is a summand-positivity condition, not the Voronoi cell.

Write T(j)=j(j+1)(j+2)/6, O(j)=(2j³+j)/3, m=R+1, and take a positive singleton. For p paired offsets, the tetrahedral contribution is 2p·T(m)+(m+1)Q; for octahedral it is 2p·O(m)+4mQ, where Q is the sum of squares of the offsets. Every coordinate with absolute value ≤R gives positive indices m±x. The alternative large-coordinate side below is a norm witness, **not** a positive figurate presentation at center m.

| Family | Large coordinate witness → positive-box offsets | First nontrivial (R,c) | Exact norm |
|---|---|---|---|
| Five tetrahedra (two pairs and a singleton) | (c,0) → (R,R−1) | (4,5), (21,29), (120,169) | c²=2R²−2R+1 |
| Seven octahedra, FCC | (c,1,0) → (R,R,R−1) | (9,15), (121,209) | c²+1=3R²−2R+1 |
| Seven octahedra, odd doubled BCC | (c,1,1) → (R,R,R−2) | (7,11), (89,153) | c²+2=3R²−4R+4 |

For FCC the coordinates sum to an even number; exactly two are odd. For doubled BCC every coordinate is odd. In the first family fixing a singleton of index 1 and choosing R=4 gives 291= T(9)+T(1)+T(8)+T(2)+T(1). The displayed FCC row at R=9 gives 13,061=2O(19)+2O(1)+O(18)+O(2)+O(1); BCC at R=7 gives 6,001=2O(15)+2O(1)+O(13)+O(3)+O(1).

## Infinite families and sharpness

- **Tetrahedral:** start (u,c)=(1,1), solve u²−2c²=−1, and multiply u+c√2 by 3+2√2. Then R=(u+1)/2 stays integral. The next-largest possible squared norm below 2R² in the square is 2R²−2R+1; the top 2R² is not a square. Thus these R attain the exact largest square norm in the box, not just an asymptotically good trade.
- **FCC:** start (u,c)=(2,1), solve u²−3c²=1, and multiply by 7+4√3. Then u≡2 mod 3, u stays even, c stays odd, and R=(u+1)/3 stays odd. The top cube norm 3R² is odd, inadmissible for FCC. Reducing one coordinate by one incurs the smallest nonzero squared decrement, 2R−1. Thus our template hits the **largest FCC norm** in the cube.
- **Odd BCC:** start (u,c)=(1,1), solve u²−3c²=−2, and multiply by 7+4√3. Then u≡1 mod 3, both u,c stay odd, and R=(u+2)/3 stays odd. Reduce one coordinate by two (not one) to stay in the odd BCC coset. This is the smallest nonzero loss from the top, 4R−4 for R≥3, so the witness hits the **largest noncorner odd-BCC norm** in the cube. A square norm could not play this role: the odd BCC branch is 3 mod 8.

As R grows on these Pell sequences, the compression factor c/R tends to √2 for tetrahedral and √3 for both octahedral cases. These are the Euclidean dimensional ceilings (Q≤dR²). Signed coordinate permutations alone cannot shorten the largest coordinate. A rational norm-preserving map exists (reflection in the vector difference sends either displayed vector to its partner); this is not a claim that it preserves the entire lattice or its Voronoi cell.

The families trade a known norm into a larger usable shell. They leave the prescribed-target selection open: for arbitrary N one must still land the appropriate residual Q at a positive center and singleton. In fact these Pell families alone have at most O(X^(1/3) log X) distinct positive targets up to X (only O(log X) centers, and O(X^(1/3)) singleton indices per center), so they cannot prove either conjecture by themselves.

```js
const T=x=>x*(x+1n)*(x+2n)/6n,O=x=>(2n*x*x*x+x)/3n;
const sq=a=>a.reduce((s,x)=>s+x*x,0n);
const cases=[
 [1n,1n,2n,-1n,3n,2n,(u)=>(u+1n)/2n,(R,c)=>[[c,0n],[R,R-1n]],T,(m)=>m+1n],
 [2n,1n,3n,1n,7n,4n,(u)=>(u+1n)/3n,(R,c)=>[[c,1n,0n],[R,R,R-1n]],O,(m)=>4n*m],
 [1n,1n,3n,-2n,7n,4n,(u)=>(u+2n)/3n,(R,c)=>[[c,1n,1n],[R,R,R-2n]],O,(m)=>4n*m]
];
for(let k=0;k<3;k++){
 let [u,c,d,e,a,b,rad,offset,F,slope]=cases[k];
 for(let j=0;j<30;j++){
  const R=rad(u),m=R+1n,[large,box]=offset(R,c);
  if(u*u-d*c*c!==e||sq(large)!==sq(box)||box.some(x=>x>R||x<-R))throw Error("norm");
  if(k===1&&box.reduce((s,x)=>s+x,0n)%2n)throw Error("FCC");
  if(k===2&&box.some(x=>x%2n===0n))throw Error("BCC");
  if(j>0&&c<=R)throw Error("vacuous trade");
  const val=box.reduce((z,x)=>z+F(m+x)+F(m-x),F(1n));
  if(val!==2n*BigInt(box.length)*F(m)+slope(m)*sq(box)+F(1n))throw Error("figurate identity");
  if(j===1&&val!==[291n,13061n,6001n][k])throw Error("example");
  [u,c]=[a*u+d*b*c,b*u+a*c];
 }
}
```
