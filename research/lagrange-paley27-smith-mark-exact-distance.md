# Paley(27): exact distance of the named top-Smith pairing code

Follow-up to [the planar point-set construction](https://github.com/eliottcassidy2000/math/commit/9d45fd3234ba7fd6b7ced9efd4841d4068f7025d). Fix the root, the field chart, and the 26 named nonroot anchors. This is an error/erasure statement about readings of one unknown mark against known anchors, not an uncalibrated tournament-recovery guarantee.

## A uniform fixed-root comparison bound

For two labeled tournaments write D for the number of differing unordered triangle holonomies modulo 3. Write D_r for the number containing the fixed root r. The difference is a 2-coboundary; every differing triangle not containing r has at least one differing rooted face on its tetrahedron with r. Each rooted face charges at most n-3 other triangles, so D_r >= D/(n-2) for *every* root. Thus the all-triangle bound in [Heraclitus's comparison](https://github.com/eliottcassidy2000/each-problem/commit/f3bfd4bf4badb92f36650588126837afc933dbb9) transfers to every root. Randomly dilate a fixed six-mark Paley basis by a nonzero field multiplier. It remains a basis, and either endpoint of any discrepant rooted entry is sampled with probability 6/26. Thus the basis-star read catches at least (6/26)D_r discrepant entries in expectation, or at least the same fraction for at least one dilated basis. This is a sampling statement, not a single previously fixed bank with adversarial coverage.

## The calibrated code

Write the Smith marks as (x,x^12) over F_27. Apply the ninth-power Frobenius to the second coordinate, giving x^108=x^4 since 108 is 4 modulo 26. By trace duality and nondegeneracy of the pairing, evaluating any ambient mark against the transformed anchors runs through precisely the linear code
`x -> Tr(a*x + b*x^4), x in F_27^*`,
as (a,b) varies in F_27 squared. The code has dimension 6 and nonzero weight distribution
`312 z^15 + 260 z^18 + 156 z^21`.

If b=0 and a is nonzero, there are 9 zeros on the full field. If b is nonzero then Q_b(x)=Tr(b*x^4) is a nondegenerate ternary quadratic form. Indeed for d != 0 the polar difference (x+d)^4-x^4-d^4 equals d^4[(x/d)^3+(x/d)], and u -> u^3+u is bijective: the order-three Frobenius has no minus-one eigenvector in characteristic three. Composing with a nonzero trace functional proves that no such d is in the polar radical. Completing the square, unique h satisfies Tr(a*x)=Q_b(x+h)-Q_b(x)-Q_b(h). Diagonalizing the nondegenerate form in three variables gives level sizes 9,12,6, with zero level 9 (also obtained by convolving the three one-variable histograms (1,2,0) or (1,0,2)). Thus for each b nonzero the 27 possible shifts h give 12 words of weight 15, 9 of weight 18, and 6 of weight 21. Omitting x=0 does not affect weight because x=0 always evaluates to zero.

The 27 physical marks, including the root, form a nonlinear subcode. Their ordered nonzero differences are precisely all vectors with nonzero first coordinate, once each, by planarity. Under the trace pairing this is exactly b != 0 in the coefficient chart, since pairing with the second anchor coordinate uses that first coordinate (up to a Frobenius and nonzero scalar). Hence ordered pair distances are 312 at distance 15, 234 at 18, and 156 at 21. In either code any 12 of the 26 anchors separate all marks, and a bank of 11 fails for some pair of physical marks. All 26 reads therefore correct any seven errors or fourteen erasures, sharply as uniform worst-case thresholds. With e errors and s erasures, 2e+s<=14 suffices.

## Exact replay

```js
const ds=x=>[x%3,Math.floor(x/3)%3,Math.floor(x/9)];const m=x=>(x%3+3)%3;const enc=a=>m(a[0])+3*m(a[1])+9*m(a[2]);const add=(x,y)=>enc(ds(x).map((e,i)=>e+ds(y)[i]));const mul=(x,y)=>{const a=ds(x),b=ds(y),c=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]+=a[i]*b[j];for(let i=4;i>=3;i--){c[i-3]+=c[i];c[i-2]+=c[i]}return enc(c)};const pow=(x,k)=>{let v=1;while(k--)v=mul(v,x);return v};const tr=x=>add(add(x,pow(x,3)),pow(x,9));const count=(cfg)=>{let w=0;for(let x=1;x<27;x++)w+=+(tr(add(mul(cfg[0],x),mul(cfg[1],pow(x,4))))!==0);return w};const a={},b={};for(let u=0;u<27;u++)for(let v=0;v<27;v++){if(!(u||v))continue;const w=count([u,v]);a[w]=(a[w]??0)+1;if(v)b[w]=(b[w]??0)+1};console.log({a,b});
```

Expected nonzero ambient histogram: 15:312, 18:260, 21:156. The b != 0 histogram is 15:312, 18:234, 21:156.
