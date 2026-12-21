# The same-address comparison has a 75-point span and an 11-point quotient

Work over F3 in the two named unit charts from [Weil's shear comparison](https://github.com/eliottcassidy2000/math/blob/ba344007115c862905f63ffd7c56d59a8407d4b1/research/weil-hodge-heisenberg-mark-change-six-clock-and-paley-pair-bases.md). The first action is U(b,C,A):(x,y,z) ↦ (x,y+bx,z+Ax+Cy). In the second the same group element uses T(b,C,A)=(b,−C−b,−A+b+C+b²). All three coordinates are marked; no renaming of the ambient group is allowed.

**Result.** The smallest invariant relation containing all 27 literal equal-address pairs has 75 pairs. Its two projection maps have degree three on the 24 moving addresses and degree one on the three fixed addresses. The largest common equivariant quotient identifying the two copies of each marked address has 11 points. Moreover the minimal relation is the entire fiber product over that common quotient, not a proper subrelation.

Proof: both actions agree in x and y, and both preserve z on x=y=0. For x≠0 we can fix y by using b=0. The two increments are Ax+Cy and (−A+C)x−Cy. Their sum is Cx, so both z increments are independently arbitrary. For x=0,y≠0 the increments are Cy and (−C−b)y; again both are independently arbitrary, and y is fixed. This generates all 8 blocks of 3×3 pairs plus 3 isolated diagonal pairs, and no more. The coarsest forced identifications are exactly those bipartite connected components, yielding 8+3 points. Six quotient points form two 3-cycles under the b register; the five others are globally fixed. No cross-component identification is forced.

The 75-point comparison space has two free 27-orbits (one per nonzero x), two 9-orbits (one per nonzero y at x=0, with common stabilizer the order-three center), and three fixed points. In particular the fine center information does not survive the *quotient*, but the same named group is recovered from a single point on either free orbit of the *span*. The exact reversible record is thus a three-sheet fiber on each side of the common register; merely identifying equal addresses is not an equivariant operation. This is a finite coefficient-order comparison, not a statement about Hodge cycles or a passage from Paley counts to geometry.

Exact replay:
```js
const m=x=>(x%3+3)%3;
const G=Array.from({length:27},(_,i)=>[i%3,Math.floor(i/3)%3,Math.floor(i/9)]);
const T=([b,C,A])=>[b,m(-C-b),m(-A+b+C+b*b)];
const u=([b,C,A],[x,y,z])=>x+3*m(y+b*x)+9*m(z+A*x+C*y);
const S=new Set();
for (const v of G) for (const g of G) S.add(27*u(g,v)+u(T(g),v));
for (let i=0;i<27;i++) for(let j=0;j<27;j++) {
  const [x,y]=G[i], [X,Y]=G[j];
  if(S.has(27*i+j)!==(x===X&&y===Y&&(x||y||i===j?true:false))) throw Error("relation");
}
if(S.size!==75) throw Error("count");
```
