# Erdős #592: even the full primitive difference ray plus polynomial scale tests is insufficient

[Lagrange's signed-mask obstruction](https://github.com/eliottcassidy2000/math/blob/ab068fa4a2e17e7200f63460df79e1bb9033eec0/05-knowledge/results/lagrange_erdos592_signed_mask_and_modular_certificate_barrier_20261212.md) leaves exact magnitude reads outside its scope. Here is a different full-rank obstruction: a rule can read **every relative signed magnitude** without restriction, and finitely many polynomial tests can read the actual unbounded magnitudes across the entire tape. That still cannot witness a negative answer to [Erdős #592](https://www.erdosproblems.com/592).

## Model and result

Write α=ω^(ω³) as the ordered nonnegative integer coefficient tapes of finite support on λ=ω³, ranked by their largest disagreement. For an ordered pair x<y let d=y−x, δ=max supp(d), σ the entire named sign mask of d, and `prim(d) = d/gcd(|d_j|: d_j≠0)`. In particular prim(d) knows all ratios of nonzero differences, not just signs. At coordinate j fix any modulus D_j≥1 and saturation cutoff C_j≥0 (no uniform bound is required). The edge rule may depend arbitrarily on

- the complete signed primitive ray prim(d);
- both tapes reduced coordinatewise modulo their specified D_j, and the whole clipped difference tape, retaining the sign and min(|d_j|,C_j) at every coordinate;
- the signs, including equality, of P_i(d)−h_i(δ,σ), for a fixed finite catalogue of real polynomials P_i.

A polynomial here is a sum of monomials of bounded degree with arbitrary coefficients on the named coordinates. On any finite support the evaluation is an ordinary polynomial; the coefficients and locality need not be bounded. Thresholds h_i can vary arbitrarily with the exact split and full sign mask (equivalently they can use the clipped tape on the saturated copy below). The final Boolean rule can choose which members of the catalogue to use based on any of its inputs, including the primitive ray. This permits a large class of nonlocal signed difference comparisons, not arbitrary access to the absolute scale through independent nonlinear tests.

**Theorem.** If this blue graph has no triangle, it has an independent subset of order type α.

## Padding makes the scale 1↔2 unobservable on a full copy

For every nonconstant polynomial P_i, take its top positive-degree homogeneous part H_i. Some finite set of coordinates supports a nonzero restriction of every H_i: union the coordinates of one nonzero monomial from each. On the resulting finite space their product is a nonzero polynomial, so one strictly positive integral vector u on those coordinates, each entry divisible by its D_j, satisfies H_i(u)≠0 for every such i. Coefficients not in the finite set of coordinates are zero. If all P_i are constant, choose any nonzero finite positive direction instead.

Use all finite-support tapes x_j on the exponent tail above supp(u). The tail has order type λ, so these tapes, ordered by largest disagreement, already have type α. Enumerate them without requiring the enumeration to respect their order. Let M multiply each coordinate j by a positive multiple M_j of D_j larger than C_j. Build

    y_j = M x_j + T_j u

with integer T_j>0, increasing with enumeration index. This preserves every highest disagreement and makes both modular tapes zero. For any fixed earlier j' and new j the ordered difference d, on inserting T_j, is of the form v±T_j u for a fixed finitely supported v. Its entire sign mask is constant once T_j is sufficiently large, since the upper differences are fixed and all padding entries stabilize in sign. Its clipped tape also stabilizes: upper nonzero differences are saturated by the M_j, and lower nonzero differences are saturated eventually by T_j−T_(j'). Then the threshold of each test is fixed for this pair. If P_i has positive degree l_i, for either s=1 or s=2 the leading term of P_i(s d) is

    (±s)^l_i H_i(u) T_j^l_i,

which is nonzero and has the same sign for the two positive scale factors s. Thus the signs of P_i(d)−h_i and P_i(2d)−h_i eventually coincide, with constants immediate. Choose T_j large enough for the finitely many earlier pairs.

Now suppose some ordered pair from the resulting full-type copy is blue. Take its exact ordered difference d. Choose a finite-support integral transcript z with every coefficient a multiple of its D_j, large enough that z,z+d,z+2d are nonnegative. These three tapes are increasing in the ordinal order because the highest nonzero coordinate of d is positive. Their pair differences are d,d,2d. They have identical primitive rays, sign masks, and clipped values, all endpoint modular tapes are zero, and the polynomial tests agree by construction. Thus all three pairs are blue, a contradiction. The whole copy is red.

This adds real positive-degree scale readings and an arbitrary primitive-direction lookup to the earlier [finite bilinear score barrier](https://github.com/eliottcassidy2000/math/commit/b59d05b0275513cdee767d0a45ec1098ad30b8ac). It does not decide whether one can build a counterexample with scale tests whose complexity keeps growing, exact scale equality depending on the full primitive ray, or pair reads depending on the common upper coefficients. For example a threshold changing arbitrarily with prim(d) need not stabilize along the padding direction. Nor does this test establish the unrestricted positive answer.

## Separate numerical check-in

The 2:1 operation here is a scale change **along a fixed ray** and is used only because (d,d,2d) closes a triangle. The old [odd-square bracket theorem](https://github.com/eliottcassidy2000/math/blob/dcde507e3735581038b0dedf4447394726ec344f/05-knowledge/results/procgen_numerology_20260923_odd_square_brackets.md) tests the opposite kind of stable comparison: whether p and 2p fit in the same odd-square interval. It singles out 2,3,11, but that is not a step in the ordinal proof. The [archive's coalescence of affine Collatz clocks](https://github.com/eliottcassidy2000/math/blob/d304d4366a59d00db18234c57c659f44ac4b1017/01-canon/theorems/THM-4610-rank-one-haar-coalescence-for-the-base-p-collatz-maps-on-z-p.md) likewise distinguishes behavior after passing to a constrained input class from a universal statement about integer inputs; here the full ordinal order type of the padded copy is an explicit part of the proof.

## Replay

Checks 22,464 finite pairs using nonlocal polynomial comparisons of degrees two, three and four, both scale factors, arbitrary non-monotone enumeration, sign/split-based thresholds, and preservation of the modulus and leading disagreement.

```js
const sgn=x=>x>0n?1:x<0n?-1:0;
const U=[1n,2n,0n,0n,0n],D=6n;
const X=Array.from({length:27},(_,i)=>[0n,0n,BigInt(i%3),BigInt(Math.floor(i/3)%3),BigInt(Math.floor(i/9))]);
const largest=(x,y)=>{for(let k=x.length-1;k>=0;k--)if(x[k]!==y[k])return k;return -1;};
let checks=0;
for(let seed=1n;seed<=64n;seed++){
 const P=[
  z=>seed*z[0]**3n-z[1]*z[3]**2n+z[4]**2n,
  z=>z[1]**4n-seed*z[0]**3n*z[2]+z[3],
  z=>-seed*z[0]*z[1]+z[4]**2n,
 ];
 const Y=[];
 function check(a,b,k,checkThreshold){
  const d=b.map((v,i)=>v-a[i]), e=largest(a,b);if(e!==k||e<2||d[e]<=0n)return false;
  const ell=sgn(d[0]);if(!ell||sgn(d[1])!==ell)return false;
  const h=(d.slice(2).map(sgn).reduce((s,v)=>s*3+v,0)+e*13+ell*7)*Number(seed)**2;
  return [1n,2n].every(v=>P.every((p,i)=>sgn(p(d.map(x=>v*x))-BigInt(h+i))===[ell,1,-1][i]));
 }
 for(let j=0;j<X.length;j++){
  const x=X[(j*5)%27];
  for(let T=1n;;T++){
   const y=x.map((v,i)=>D*(v+T*U[i]));
   if(Y.every(([u,z])=>{const k=largest(u,x);return x[k]>u[k]?check(z,y,k):check(y,z,k);})){
    Y.push([x,y]);break;
   }
  }
 }
 for(let i=0;i<Y.length;i++)for(let j=i+1;j<Y.length;j++){
  const [x,p]=Y[i],[y,q]=Y[j], k=largest(x,y);
  if(p.some(t=>t%D)||q.some(t=>t%D)||!(x[k]<y[k]?check(p,q,k):check(q,p,k)))throw Error("padding test");
  checks++;
 }
}
console.log(checks);
```
