# Binary degree nine: six copies really are needed in the full-period class

The [line–shift dichotomy](https://github.com/eliottcassidy2000/absolute-shtuka/blob/102f198af478b6524bf0a43ce4d8184245d6ea9f/notes/project11-frobenius-lines-sidon-or-subfield-exact-banks.md) leaves open whether five distinct reads suffice against two erasures for full projective period nine. **Over F₂ they do not.** The universal distance with n distinct labels, restricted to binary rank-three packets of full projective period nine, is 1 for an optimal three-read bank and n−3 for every bank of size 4≤n≤9. Thus the six-read bound for two erasures is sharp without the repeated cubic-subfield phases.

## Exact bad-triple classification

Precisely the unit-step three-term progressions in Z/9 are universally nonsingular. A unit step generates the full Galois group, so these are consecutive rows for a generator and are ordinary Moore bases for any rank-three packet. There are 27 such triples, in the three translation classes {0,1,2}, {0,1,5}, and {0,2,4}.

For all seven other classes, the following explicit binary packets (1,x,y) of full projective period nine witness dependence. Integers are the coefficient bit words in F₂[z]/(z⁹+z⁴+1) with the constant bit least significant.

| representative depth triple | x | y |
|---|---:|---:|
| 0,1,3 | 12 | 180 |
| 0,1,4 | 8 | 480 |
| 0,2,3 | 18 | 326 |
| 0,2,5 | 8 | 208 |
| 0,3,4 | 22 | 334 |
| 0,3,5 | 2 | 156 |
| 0,3,6 | 2 | 28 |

For independent checking, all 511 nonzero field words appear as the successive powers of z under this reduction. Each pair lies outside the binary dependence relation y=x+1, and in each packet at least one coefficient is not fixed by cubing the **Frobenius operator** (raising to 8). Since the first coefficient is 1 and the ambient degree is 9, this excludes every proper projective period. Subtract the first Moore row from both of the others; the determinant becomes a two-product equality in the bit-word field. A replay of all 129,528 normalized full-period pairs with x<y gives the same classification, but only the seven explicit witnesses and the Moore basis theorem are needed.

## The same gap in characteristic three and under disjoint base extension

The same seven depth classes fail over F₃. Encode coefficients in base 3 with the constant trit first; use z⁹=2z³+z²+1. Multiplication by z cycles through all 19,682 nonzero words. In the same row order as the binary table, take the following (x,y) pairs:
```
(4086,4725), (18033,13830), (18081,14673), (15843,391),
(15430,11675), (15969,1715), (17790,11046).
```
To check each, test x∉F₃ and y outside {a+bx:a,b∈F₃}; at least one of x,y is not fixed by raising to 27. The minor check is now (x^(3^j)−x)(y^(3^k)−y)=(x^(3^k)−x)(y^(3^j)−y), using coefficientwise ternary subtraction. These witnesses plus the same combinatorial argument prove six, not five, in characteristic three as well.

More generally this budget holds for q=2^m or q=3^m when gcd(m,9)=1. The degree-nine witness field is linearly disjoint from the enlarged base over the prime field. Its coefficient rank and relative period therefore stay three and nine. On the witness coefficients, q-Frobenius is the m-th power of the original Frobenius; multiplying depth labels by m permutes the good unit progressions and all other triples. Transport the seven witness classes along that permutation. This argument does not assert the budget for extensions with 3 dividing m or other prime characteristics.

## Why no four labels can all have good triples

If a four-set had only good triples, apply a translation and scale by a unit so one triple is {0,1,2}. The only other elements that can form a good triple with {0,1} are 5 and 8: they are the other midpoint and the backwards endpoint. But neither {0,2,5} nor {0,2,8} is a three-term progression. Hence every bank of at least four labels contains a triple that can be collinear for a full-period packet. Conversely the line–shift dichotomy gives at most three collinear labels in this degree: a proper subgroup has size at most three, and a cyclic difference packing of four would require twelve distinct nonzero differences in a group with only eight. This proves the exact distance. The claim is for binary model packets, not for arbitrary prime characteristics or for the released auxiliary.

## Check the finite witnesses

```js
const P=529,M=512,C=511,E=[],L=new Int16Array(M).fill(-1);
let z=1;
for(let i=0;i<C;i++){
 if(L[z]>=0)throw Error("short multiplicative period");
 L[z]=i;E.push(z);z<<=1;if(z&M)z^=P;
}
if(z!==1)throw Error("cycle");
const f=(x,j)=>E[L[x]*(1<<j)%C], mul=(x,y)=>x&&y?E[(L[x]+L[y])%C]:0;
for(const [j,k,x,y] of [[1,3,12,180],[1,4,8,480],[2,3,18,326],
 [2,5,8,208],[3,4,22,334],[3,5,2,156],[3,6,2,28]]){
 if(x<=1||y<=1||x===y||x===(y^1)||f(x,3)===x&&f(y,3)===y)throw Error("rank/period");
 if(mul(x^f(x,j),y^f(y,k))!==mul(x^f(x,k),y^f(y,j)))throw Error("minor");
}
```
