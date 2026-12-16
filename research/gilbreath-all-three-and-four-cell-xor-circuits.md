# All three- and four-cell parity circuits in the Gilbreath triangle

[Littlewood's dyadic XOR strips](https://github.com/eliottcassidy2000/math/blob/41de85e5a25b718e56c6e6b8c97326b862eb84c2/research/littlewood-gilbreath-two-strip-rank-and-dyadic-xor-circuit.md) exhibit a family invisible to pair checks, and [Erdős's graphical/Fano boundary](https://github.com/eliottcassidy2000/math/blob/3df24b8004bf6d87c5c53b95dc850b5f3440b217/research/gilbreath-dyadic-anchor-graphic-matroid-and-fano-boundary.md) shows that ordinary edges do not always suffice. Here are the *complete* smallest circuits for distinct individual cell reads, including the first four-cell circuit that cannot be split into two triangles through one extra cell.

Write x for a column shift and y=1+x for a depth shift. A cell at (a,b) reads the polynomial x^a y^b over F₂. The polynomial model is exact for absolute differences modulo two. Distinct cells correspond to distinct polynomials. For algebra one can regard ratios as Laurent S-units x^a y^b with integer exponents.

**Three cells.** Every three-cell circuit is a translate and dyadic dilation of {1,x,y}. Divide the sum by its common minimum powers of x and y. At x=0 exactly two terms attain the minimum x exponent; at y=0 exactly two attain the minimum y exponent. These pairs cannot be identical or two cells coincide. Thus the terms are 1,x^r,y^s with r,s>0. Degree at infinity gives r=s and the binomial product gives r a power of two: if r has more than one binary digit, (1+x)^r contains an intermediate monomial. In particular the units u for which 1+u is a unit have exponent vectors (r,0),(−r,0),(0,r),(0,−r),(r,−r),(−r,r) for powers of two r.

**Four cells.** Every four-cell circuit is either the symmetric difference of two three-cell circuits with a single common auxiliary cell, or a translate and dyadic dilation of
`{1, x³, xy, y³}`.
The latter really cannot be decomposed through a cell: the three complementary pair sums obtained by pairing 1 are all divisible by x²+x+1, a polynomial distinct from x,y. Dyadic dilation raises this common nonunit factor to a power of two. These four-term dependencies are minimal, since any three summing to zero would force the fourth to be zero.

**Proof of completeness.** First divide by common minimum powers. Group the four terms by the parities of (a,b), as A², xB², yC², xyD², where A,B,C,D are the sums of the halved monomials in the indicated groups. Since y=1+x and x is not a square in F₂(x), the vanishing relation is equivalent to
`B=C+D,  A=C+xD`.
If all four terms are in one parity group, take a Frobenius square root and repeat (after removing the common monomial). This reduces the maximum exponent difference. If exactly two groups are used, their coefficients 1,x,y,xy belong to different square classes and are independent over F₂(x²), so each group must sum to zero. Four distinct terms cannot supply two such groups: each needs at least three terms. If three groups are used, one of A,B,C,D vanishes. The displayed equations force each nonempty group sum to be a monomial multiple of either singleton group sum. The group sizes are 2,1,1, so the two terms in the repeated parity group sum to a unit after squaring back. This provides an auxiliary cell and a two-triangle decomposition. (The sum is a polynomial S-unit, hence has nonnegative exponents.)

If all groups have one term, put u=C/D. Then 1+u and x+u are both units. Thus the exponent vectors for u and u/x both belong to the six rays for the three-cell calculation. Their difference is (1,0); the only possibilities are u=x²,x^(−1),y,x/y. Substituting into { (u+x)², x(u+1)², yu², xy } gives in all four cases a monomial multiple of {1,x³,xy,y³}. Undo the common factor and square roots. This classifies all four-cell minimal dependencies.

**Finite census.** In the triangle a+b≤50, there are 83,034 four-cell dependencies, of which 3,375 cannot split into two triangles by an extra cell. The latter number is given without a search by Σ_{q=1,2,4,…;3q≤50} binom(50−3q+2,2). Under fair independent top bits, any such four-cell circuit has rank three; the full joint read rejects half the assignments despite every three-cell subbank allowing them. The classification itself holds for every input tape, not just fair ones.

```js
const L=50, rows=[];
for(let a=0;a<=L;a++){
  let p=1n;
  for(let b=0;b<=L-a;b++){ rows.push([a,b,p<<BigInt(a)]); p^=p<<1n; }
}
const seen=new Map(), units=new Set(rows.map(w=>w[2])); let all=0, atomic=0;
for(let i=0;i<rows.length;i++)for(let j=i+1;j<rows.length;j++){
  const s=rows[i][2]^rows[j][2], old=seen.get(s)||[];
  for(const [k,l] of old)if(l<i){
    all++;
    if(!units.has(s)&&!units.has(rows[i][2]^rows[k][2])&&!units.has(rows[i][2]^rows[l][2]))atomic++;
  }
  old.push([i,j]);seen.set(s,old);
}
if(all!==83034||atomic!==3375)throw Error("census");
```

An auxiliary polynomial cell never exceeds the larger total degree of the pair that sums to it, so the finite census cannot mislabel a circuit by excluding an auxiliary cell outside the displayed triangle. This is a structural parity result, not a prohibition on actual prime-gap runs or a proof of Gilbreath.
