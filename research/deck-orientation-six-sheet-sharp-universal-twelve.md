# Twelve is the least universal stock-lattice multiplier at six sheets

Take any finite stock of words r in {0,1}^5 with integer capacities u_r≥0. Let A have columns v_r=(1,r), and let b lie both in the integer column lattice of the positive-capacity stock and in its bounded zonotope A[0,u]. Then **12b has an integer packing bounded by 12u**. No smaller positive multiplier works for every such stock and target. This is the abstract six-sheet orientation model, not a claim of six geometric sheets on the sextic.

The method refines [Hadamard's five-sheet doubling proof](https://github.com/eliottcassidy2000/math/blob/87846f0c1b00b5743e983c65747eb3b2382b7ba0/research/determinant-cover-five-sheet-doubling-saturation.md) and [Euler's forced-face denominator obstruction](https://github.com/eliottcassidy2000/math/blob/5af6f811c0b7af3855ea7f4c8370096dc39e2f8b/research/deck-orientation-arbitrary-exact-scaling-denominator.md). Crucially, scale six fails even for a request with a strictly interior realization.

## Upper bound

Choose a vertex of the bounded solution polytope. Its non-bound columns are independent, since a dependence would give a nonzero interval of feasible perturbations. Extend them to a six-column cube basis B, allowing labels of zero capacity. All nonbasis coordinates are at integral bounds.

The exact minor replay below proves that full cube bases have determinant of absolute value 1,2,3,4,5 only. For determinant 1–4, scale 12 already clears every coordinate denominator.

For determinant five, every coordinate of B^(-1)c for any outside cube column c has a nonzero numerator modulo 5 and absolute value at most 4/5. If the basic vertex is not integral, its right-hand side has a nonzero class in the order-five quotient Z^6/BZ^6. Every outside column generates this quotient, and all its basic-coordinate fractions are nonzero, so every coordinate of the basic vertex is a nonintegral fifth. In particular the six basis columns in this branch have positive capacity, and the point is at least 1/5 inside every basic bound. At least one outside column has positive capacity, because b belongs to the stock lattice and its class is nonzero.

After scaling by 12, make one, two, three, or four inward moves at that outside column to repair the quotient class. The scaled capacity makes all four steps available; their images exhaust the nonzero classes, in either inward sign. The resulting basic coordinates become integer. Their displacement is at most 16/5; the scaled basic point was at least 12/5 from either bound, so reaching an *integer* beyond a bound would cost at least 17/5. Thus the repair stays within stock. This proves the upper bound for arbitrary sparse, mixed-capacity stocks, including ones of lower real rank.

## Sharp lower bound: three unit stocks

Number cube words by the integer whose five little-endian bits are r. Each row below gives six basic words I, an extra word c, determinant magnitude D, and numerators a=D·B^(-1)b and C=D·B^(-1)c. All seven listed words have capacity one. The target is b=B a/D. Its fractional packing sets the extra count to zero. In each case gcd(D,C_1,…,C_6)=1, so the full stock generates Z^6. At scale h, an extra count t is compatible exactly when the coordinates (ha−tC)/D are integers in [0,h] and t itself is an integer in [0,h].

| obstruction | I | c | D | a | C | b |
|---|---|---:|---:|---|---|---|
| h must be even | 0,3,5,10,22,25 | 1 | 4 | 0,0,2,2,2,2 | 2,2,1,−1,−1,1 | 2,1,1,1,1,1 |
| h must be a multiple of three | 0,1,6,10,18,28 | 3 | 3 | 1,0,1,1,1,2 | −2,3,1,1,1,−1 | 2,0,1,1,1,1 |
| six fails in the interior | 0,3,5,10,22,25 | 13 | 4 | 2,2,1,3,3,1 | −2,−2,5,3,−1,1 | 3,1,2,1,1,1 |

In the first two stocks a coordinate starts at zero and moves downward whenever t>0, so t is forced to vanish. Those stocks require, respectively, h even and h divisible by three. Thus any universal scale is divisible by six. In the third stock, at h=6 the third coordinate forces t≤6/5, but its integrality requires t≡2 (mod 4). This is impossible. At scale one, the real feasible interval contains t=1/10 with every coordinate strictly between zero and one. Since the column map has full rank, the target lies in the interior of the zonotope. Hence the extra obstruction does not come from a forbidden face.

There is a second interior example using the determinant-five basis [0,3,5,14,22,25] and extra word 2, with a=(1,1,1,2,2,3), C=(3,3,−2,1,1,−1). Its exact conditions are 0≤t≤h/3 and t≡2h (mod 5). The failing scales are exactly 1,2,4,7, so the gap pattern is genuinely different from the forced-face denominator test.

## Exact replay (JavaScript)

```js
const V=Array.from({length:32},(_,n)=>[1,...[0,1,2,3,4].map(i=>n>>i&1)]);
function det(A){
 A=A.map(x=>[...x]);let s=1,l=1;
 for(let k=0;k<A.length-1;k++){
  let r=k;while(r<A.length&&!A[r][k])r++;
  if(r===A.length)return 0;
  if(r!==k){[A[r],A[k]]=[A[k],A[r]];s=-s;}
  const a=A[k][k];
  for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++)
   A[i][j]=(a*A[i][j]-A[i][k]*A[k][j])/l;
  l=a;
 }
 return s*A.at(-1).at(-1);
}
const cr=(B,c,D)=>B.map((_,i)=>Math.sign(D)*det(B.map((v,j)=>i===j?c:v)));
const H={};let outside=0;
function go(I,s){
 if(I.length<6){for(let i=s;i<=32-(6-I.length);i++)go([...I,i],i+1);return;}
 const B=I.map(i=>V[i]),D=det(B),d=Math.abs(D);
 if(!Number.isInteger(d)||d>5)throw Error(I);
 H[d]=(H[d]??0)+1;
 if(d===5)for(let c=0;c<32;c++)if(!I.includes(c)){
  const C=cr(B,V[c],D);if(C.some(x=>!Number.isInteger(x)||Math.abs(x)<1||Math.abs(x)>4))throw Error([I,c,C]);
  outside++;
 }
}
// Flipping the bit coordinates of any chosen basis corner sends it to zero,
// preserving absolute determinants and replacement numerators.
go([0],1);
if(JSON.stringify(H)!=='{"0":65625,"1":80856,"2":20232,"3":2412,"4":726,"5":60}'||outside!==1560)throw Error([H,outside]);
const W=[
 [[0,3,5,10,22,25],1,4,[0,0,2,2,2,2],[2,2,1,-1,-1,1]],
 [[0,1,6,10,18,28],3,3,[1,0,1,1,1,2],[-2,3,1,1,1,-1]],
 [[0,3,5,10,22,25],13,4,[2,2,1,3,3,1],[-2,-2,5,3,-1,1]],
 [[0,3,5,14,22,25],2,5,[1,1,1,2,2,3],[3,3,-2,1,1,-1]]
];
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
for(const [I,c,d,a,C] of W){
 const B=I.map(i=>V[i]),D=det(B);
 const b=B[0].map((_,j)=>B.reduce((s,v,i)=>s+a[i]*v[j],0)/d);
 if(Math.abs(D)!==d||C.join()!==cr(B,V[c],D).join()||C.reduce(gcd,d)!==1||b.some(x=>!Number.isInteger(x)))throw Error([I,c,b]);
}
```
