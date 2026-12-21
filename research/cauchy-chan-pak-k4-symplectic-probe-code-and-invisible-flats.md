# K4 probe space: symplectic opposite edges and its 1,080 invisible flats

The [full K4 probe-space census](https://github.com/eliottcassidy2000/math/blob/dd6ea178589f8813e271b411c6df0854a1cb1f3c/research/cauchy-chan-pak-k4-entire-probe-space-weight-enumerator.md) found that every nonzero cubic endpoint coset has the same enumerator. This follows from one quadratic form on the tetrahedron: pair **opposite edges**. It also classifies the smallest core sets invisible to XOR aggregation of every probe.

Let the orientation coordinates in lexicographic order be x_0,...,x_5, and set
```
q(x)=x_0*x_5+x_1*x_4+x_2*x_3.
```
For fixed endpoints of a spanning path, multiply q by the variable of the opposite edge (the edge between the two middle vertices). Of the resulting three terms, one has a squared variable and is quadratic on the Boolean cube; the other two are exactly the two marked spanning-path monomials for those endpoints. Thus the probe space already identified by its rank is exactly
```
C = RM(2,6) + q * {linear forms}.
```

The polar form B of q is the nondegenerate alternating form pairing opposite edge coordinates. For every symplectic change of variables g, q(gx)−q(x) is linear, so multiplying that difference by a linear form stays inside RM(2,6). Hence C is invariant under the full symplectic group, not just permutations of the four vertices. This group acts transitively on nonzero linear forms, by extending each dual vector to a symplectic basis. This proves that all 63 nonzero cubic cosets have equal weights, not just equal counts in the finite replay.

## A short explanation of weight 12

It suffices to use the coset q*x_0. Split the function on x_0=0 and x_0=1. On the five remaining coordinates, the two restrictions are quadratic functions whose polar forms differ by the fixed rank-four form q_0=x_1*x_4+x_2*x_3. Their affine parts are independently free: the coefficient of x_0 in a general quadratic is an arbitrary affine form of the remaining coordinates. If a five-variable quadratic has polar rank r, among the 64 affine shifts there are 2^r at either weight `16 ± 2^(4−r/2)`, the rest at 16. This follows by squaring its Walsh sum: the sum is zero unless the linear shift fits the radical, and then its square is 2^(10−r). Changing the constant interchanges the signs.

The two polar ranks belong to {0,2,4} and sum to at least four. The rank pairs (0,4) and (4,0) give weight 0+12, while (2,2) gives minimum 8+8, and the others give more. There is exactly one polar-form pair of each of the types (0,4) and (4,0). In each, the zero slice has one zero function and the rank-four slice has 16 shifts of weight 12. This proves the minimum 12 and its multiplicity 32 per cubic coset. The 1,024-pair replay below reproduces the entire enumerator without inspecting 2^28 words.
```js
console.log((()=>{
 const P=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)P.push([i,j]);
 // y are the five variables other than x0; q0=y0*y3+y1*y2.
 const off=(1<<P.findIndex(([i,j])=>i===0&&j===3))|(1<<P.findIndex(([i,j])=>i===1&&j===2));
 function rk(h){let rows=new Uint8Array(5);P.forEach(([i,j],b)=>{if(h>>b&1){rows[i]^=1<<j;rows[j]^=1<<i;}});
 let r=0;for(let i=0;i<5;i++){let j=rows.findIndex((x,k)=>k>=r&&x>>i&1);if(j<0)continue;[rows[r],rows[j]]=[rows[j],rows[r]];for(let k=r+1;k<5;k++)if(rows[k]>>i&1)rows[k]^=rows[r];r++;}return r;}
 const counts=Array.from({length:3},()=>[0,0,0]),out=Array(65).fill(0);
 const profile=r=>[[16-(1<<(4-r/2)),1<<r],[16,64-(2<<r)],[16+(1<<(4-r/2)),1<<r]];
 for(let h=0;h<1024;h++){let r=rk(h),s=rk(h^off);counts[r/2][s/2]++;for(let [i,a] of profile(r))for(let [j,b] of profile(s))out[i+j]+=a*b;}
 return {counts,out:out.flatMap((x,i)=>x?[[i,x]]:[])};
})());
```

## Precisely 1,080 minimum invisible XOR trades

A set of named cores is XOR-invisible if the XOR of the probe responses across the set vanishes for *every* legal probe. Its indicator is in C's dual, which is contained in the degree-at-most-three Boolean code because C contains RM(2,6). For completeness, RM(2,6) and RM(3,6) are orthogonal: the product of their monomials has degree at most 5 and sums to zero; their dimensions sum to 64.

A degree-at-most-d nonzero Boolean function on m variables has weight at least 2^(m−d), and equality supports an affine codimension-d flat. The lower bound follows by splitting on any variable: if both restrictions are nonzero apply induction to each; if one is zero factor an affine variable and lower the degree by one. At equality, any affine hyperplane that divides the support into two nonempty parts must divide it in half by the same bound. Translate one support point to zero. Every linear character is now either constant +1 or averages zero on the support. Fourier inversion identifies the normalized support with the uniform distribution on the annihilator of the constant characters, hence a linear subspace before translating back. The trivial cases d=0 and d=m start the induction.

Thus minimum invisible sets have at least eight cores, and any size-eight candidate is an affine 3-flat a+U. A quadratic sums to zero on such a flat. For qL, sum on the flat is the coefficient of t_1*t_2*t_3 in its restriction along a basis u,v,w of U:
```
B(u,v)L(w) + B(v,w)L(u) + B(w,u)L(v).
```
It vanishes for every linear L iff all three B pairings vanish, since the three restrictions L(u),L(v),L(w) can be chosen independently. The condition is independent of a. Hence the invisible size-eight sets are **exactly the affine Lagrangian 3-flats** for opposite-edge pairing.

There are 63 choices for u nonzero, 30 for v in u's orthogonal space outside its span, and 12 for w orthogonal to both outside their span. Divide by 168 ordered bases of a 3-space to get **135** linear Lagrangians. Each has eight distinct translates, so there are **1,080** minimum invisible sets. Every pair of distinct cores lies in 15 of them (count Lagrangians containing their nonzero difference, or use symplectic transitivity). This is invisibility of an aggregate XOR, not failure of an individual core decoder.
