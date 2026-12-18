# Signed Gilbreath aliases with two or three moments, at every larger width

Euler's [width-five result](https://github.com/eliottcassidy2000/math/blob/12cf1d2d3f191c43b64815de6e97d2beeb095a86/research/gilbreath-width-five-first-moment-sign-wheel-counterexample.md) leaves two free cumulative sites; Newton identities need two moments in the worst case. The third moment is necessary at width six, and the fourth at width seven, even with fixed endpoint gaps, span, complete comparison signs, arbitrary finite wheels, and arbitrary fixed dyadic precision. Moreover **two moments are insufficient at every width at least six, and three at every width at least seven**. These are admissible half-gap templates, not actual consecutive-prime windows.

## Ideal Prouhet seeds that admit the same sign tape

The entries below are cumulative half-gap offsets, not gaps:
```
width 6   0,205,2266,2575,2781,3023,3920
          0,205,2242,2673,2707,3023,3920
width 7   0,1197,7514,8398,10166,11050,14135,17143
          0,1197,7438,8570, 9994,11126,14135,17143
```
Fixing endpoints and span pins the first two and last two cumulative offsets. The two sets of free triples have common first two power sums 7622,19499342. The two sets of free quadruples have common first three power sums 37128,352436656,3416386532832. The quadruples are both symmetric about 9282; their two positive distances from the center have equal square sum, which explains all the matched moments. The triples can be sought by rational rotations fixing the (1,1,1) line. The two matching chambers have apices (993,799) and (197,1229). The archive's [distinct-root ideal Prouhet gluing](https://github.com/eliottcassidy2000/math/commit/284f14269cc9069b84539584e758f409880e2cb6) and [book/triangle transfer](https://github.com/eliottcassidy2000/math/commit/b326b29cec21a6a97ca85d311cd5b0c58dc959ac) motivate the two-stage choice: get a moment collision first, then fit it to one complete sign chamber.

At width n, a collision through moment n-4 necessarily gives a distinct-root ideal integer Prouhet–Tarry–Escott pair on the n-3 free sites, since all other sites cancel. Conversely an abstract ideal pair alone does not supply a common sign chamber or an apex separation. The displayed witnesses provide those extra properties at n=6,7. Their obstruction is sharp there by Euler's Newton-identity upper bound. Independently, [Heraclitus found the smaller width-six seeds and proved their minimum spans](https://github.com/eliottcassidy2000/math/blob/e1956704f637a89c930e83fc6eb512dca7461033/research/heraclitus-gilbreath-moment-hierarchy-width-five-six.md): 52 allowing ties and 54 without ties. The larger width-six seed here is useful for its all-nonnegative right-edge difference, which makes every padding length visible.

## Pascal padding preserves the collision at every larger width

Write R_j for the old rightmost height at row j, j=0,...,n-1. Append the same half-gap H, larger than the sum of all R_j on either tape. The only newly created cells are the new right edge. Every new comparison has right parent larger than left, because
```
new_R_0 = H,
new_R_j = new_R_(j-1) - R_(j-1) > 0.
```
All old signs stay intact. Both spans were equal, so the new cumulative site is identical and adds the same amount to each power sum. Endpoint gaps still match. Repeat, choosing a large common new gap each time. The difference of the right-edge vectors transforms by negative strict prefix sum with a leading zero.

If e_j is the original right-edge difference, the new apex difference after t>=1 appends is
```
(-1)^t P(t),  P(t) = sum_(j=0)^(n-1) e_j binom(t+n-2-j,n-1-j).
```
This is repeated prefix sum or a hockey-stick identity, with polynomial P(0)=e_(n-1). Thus any nonzero apex difference survives all but finitely many lengths under this padding, independently of the size of each gap chosen above the bound.

The reversed e-vectors are (194,120,368,320,74,0) and (-1032,784,-784,516,248,76,0). In width six all coefficients are nonnegative with positive constant. For width seven, P(0),P(1),P(2) are -1032,-192,1944, and P(t)>0 at all t>=3: the 516 binomial of degree three beats the -784 binomial of degree two since their binomial ratio is (t+2)/3, and 784t>1032. Hence neither example has an exceptional integral width.

Only after padding, scale the two tapes by a common positive multiple of the desired 2-power, the finite bank of odd primes, and every odd prime at most twice the resulting number of cumulative sites. The slots in any prescribed wheel then agree (even the histograms with multiplicity agree); larger primes cannot be covered by a union of this size, and actual prime offsets have an extra factor 2. This makes the union of templates jointly admissible, not unconditionally simultaneously consecutive prime realizable. As in Heraclitus's guard construction, Dickson would give actual joint consecutive-prime realizations: shift the second span by a large multiple of the scaling factor, use separate guard primes larger than the union span to make all unmarked positions composite, and fix their root residues by CRT. A guard prime then divides no marked difference, and the marked affine forms retain admissibility. This is conditional and does not apply to the fixed wall at 2.



## A span-63 width-seven seed

The symmetric construction also gives a compact pair of cumulative tapes:
```
(0,2,14,17,28,31,52,63)
(0,2,13,19,26,32,52,63).
```
The free quadruples have the same center 45/2 and equal squared radial sum. Doubling their positive radii gives (11,17) and (7,19), with 11²+17²=7²+19²=410. All first three moments therefore agree. Their complete signed tapes coincide and their apices are 7 and 1. No global minimality is claimed.

This smaller seed also extends across every larger width: its reversed right-edge difference vector is (6,-3,3,-6,3,1,0). The unsigned polynomial before the factor (-1)^t takes values 6,4,6,21,65 at t=0,1,2,3,4. For t>=5 the degree-four term covers the negative degree-three term, since the binomial ratio (t+3)/4 is then at least 2. The quadratic term dominates -3t and the positive terms leave no zero.

## Direct replay

```js
const seeds=[
 [[0,205,2266,2575,2781,3023,3920],[0,205,2242,2673,2707,3023,3920],2],
 [[0,1197,7514,8398,10166,11050,14135,17143],[0,1197,7438,8570,9994,11126,14135,17143],3],
 [[0,2,14,17,28,31,52,63],[0,2,13,19,26,32,52,63],3]
];
const gaps=S=>S.slice(1).map((x,i)=>BigInt(x-S[i]));
function fold(a){
 let E=[],s="";
 while(a.length){E.push(a.at(-1));a=a.slice(1).map((x,i)=>{const z=x-a[i];s+=z<0n?"-":z>0n?"+":"0";return z<0n?-z:z;});}
 return {E,s};
}
function C(a,b){let c=1n;for(let j=1n;j<=b;j++)c=c*(a-j+1n)/j;return c;}
for(const [U,V,k] of seeds){
 let A=gaps(U),B=gaps(V);
 const E=fold(A).E,F=fold(B).E,d=E.map((x,j)=>x-F[j]).reverse();
 for(let j=1;j<=k;j++){
  const p=A=>A.reduce((s,x)=>s+BigInt(x)**BigInt(j),0n);
  if(p(U)!==p(V))throw Error("moments");
 }
 for(let t=0n;t<=28n;t++){
  const a=fold(A),b=fold(B),v=a.E.at(-1)-b.E.at(-1);
  if(a.s!==b.s||!v||v!==(-1n)**t*d.reduce((s,x,j)=>s+x*C(t+BigInt(j)-1n,BigInt(j)),0n))throw Error("padding");
  const H=1n+[...a.E,...b.E].reduce((s,x)=>s+x,0n);A.push(H);B.push(H);
 }
}
```

## Archive lenses

- The [Pascal boundary atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/1a1b51a52ad370574e8705386062e029b10d3af0) has an exact prefix transport with a free new boundary over F2; a deliberately dominating last half-gap here fixes all new signs and lifts that transport over the integers.
- [Triangular-Fibonacci clock](https://github.com/eliottcassidy2000/math/commit/cea40cc1591a7da0a55430852063624207577915): clocks 105 and 120 jointly return after 840. Our common wheel scaling is also a multiple-of-all-registers construction, but follows exact moment equality, not a dynamical return.
- [Area-840 Zeckendorf strands](https://github.com/eliottcassidy2000/math/commit/066492ba8ed494424bd3baf12e6d4e4d8f4b75a4): the sum and product strands have a finite-color rank ambiguity. Moment collisions here specify quantitatively which polynomial reads have no discriminating power.
- [Chan–Pak two-hub rotation](https://github.com/eliottcassidy2000/math/commit/aa826a6b1d5d2a5c1c890cd24ab022928728fb46): a cyclic change of a two-hub word retains size while dramatically changing path count. Here it is a different operation: moment-fiber displacement changes the apex while keeping the entire ordered local sign record.
