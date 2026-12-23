# First plane-cover exact dimension, with inverse-Frobenius shore symmetry

**PROVED symmetry and exact reduction; FINITE-EXACT ranks.** Read [crypto-notes 195, pinned](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000195-lueck-approximation-fails/README.md). Its first characteristic-two plane cover uses q=64, slope x^8, degree cap 16 and at least 6400 solutions. We compute the exact first-cover dimension by a small character decomposition. Nothing here establishes the source's tower-wide Frobenius-root construction.

For q=2^m, h=2^t, 0≤t<m, define functions f(x,y,w) on F_q³ with degree≤d on both:
* x varying, y,w fixed;
* y varying, x and z=w+x^h y fixed.

This is precisely an assignment of consistent polynomials to the lifted lines in the first-sheet model, since d<q and each line has q distinct evaluation sites. In the source's equation w^q−w=x^h(y^q−y), every grid point has all q values of w in F_q.

## All-depth-in-field-size symmetry

Let h'=2^(m−t) when t>0, h'=1 if t=0. The explicit bijection

    (x,y,w) → (x',y',w') = (y,x,(w+x^h y)^h')

exchanges the two line families at slopes h and h'. On the old column z fixed, w' fixed, y'=x fixed; x'=y is exactly its former line parameter. On the old row w fixed, y fixed, w'+(x')^h' y'=w^h' fixed, and y'=x is exactly the old line parameter. Thus **all degree caps and dimensions agree**, with no illicit Frobenius power on the line parameter; only the sheet coordinate is twisted. The diagonal t=m/2 is genuinely self-dual.

## Exact finite character ranks

Use unique interpolation on the full field in all three variables, exponents 0..q−1. The first-shore subspace has basis x^a y^b w^c with 0≤a≤d and 0≤b,c≤q−1. On replacing w by z+x^h y, each column expands by the Lucas subset rule:

    sum_{j subset c} x^red(a+hj) y^red(b+j) z^(c−j)

where red(0)=0 and red(e)=1+(e−1 mod q−1) for positive e. This distinction between exponents 0 and q−1 is essential at zero addresses. Require zero on every resulting coefficient with y exponent>d. The entire matrix has entries in F2; its rank over F_q equals its binary rank.

Each column lives in exactly one torus character block (a+hc,b+c) modulo q−1; each output monomial has the same character. We may Gaussian-eliminate independently on (q−1)² blocks, without dropping any zero-coordinate monomials. This is a direct sum, not a lower bound.

At d=q/4 and t increasing from 0 to m−1 the dimensions are:

| q | dimensions |
|---|---|
| 4 | 8,10 |
| 8 | 27,34,34 |
| 16 | 125,166,208,166 |
| 32 | 729,1018,1458,1458,1018 |
| 64 | 4913,7090,10930,12489,10930,7090 |

In the source case q=64, h=8, the exact dimension is **12,489**, not merely the lower bound 6400. Each of the 3969 torus characters occurs: the block-dimension histogram for dimensions 1..7 is 257,899,1145,1380,252,33,3. Thus this model has no missing torus character, in contrast to h=1 with 3152 missing blocks. This is a finite rank calculation; we do not extrapolate every q's maximum from the displayed census.

## Reproducible exact calculation

```js
function calc(m,t){
 let q=1<<m,d=q>>2,h=1<<t,N=q-1,blocks=new Map;
 let red=a=>a===0?0:1+(a-1)%N;
 for(let a=0;a<=d;a++)for(let b=0;b<q;b++)for(let c=0;c<q;c++){
  let key=((a+h*c)%N)*N+(b+c)%N,B=blocks.get(key);
  if(!B){B={n:0,rows:new Map,basis:new Map};blocks.set(key,B)}
  B.n++;let v=0n;
  for(let j=c;;j=(j-1)&c){
   let y=red(b+j);
   if(y>d){
    let x=red(a+h*j),z=c-j,key2=(x*q+y)*q+z;
    let r=B.rows.get(key2);
    if(r===undefined){r=B.rows.size;B.rows.set(key2,r)}
    v^=1n<<BigInt(r);
   }
   if(j===0)break;
  }
  while(v){
   let p=v.toString(2).length-1;
   if(B.basis.has(p))v^=B.basis.get(p);
   else{B.basis.set(p,v);break}
  }
 }
 let dim=0,hist={};
 for(let B of blocks.values()){let v=B.n-B.basis.size;dim+=v;hist[v]=(hist[v]||0)+1}
 return {dim,hist};
}
```

All 20 field/shift parameter sets were computed. An independently constructed line-polynomial consistency matrix over F4 and F8 gave the same dimensions in all five small cases. The code uses exact bitset elimination, no floating arithmetic.

## Three archive roots and peer

* [Quadratic Frobenius coset cycle index](pgl2_quadratic_frobenius_coset_cycle_index_all_fields_20261214.md): semilinear exchange must retain the underlying action rather than just its square. Here inverse-Frobenius acts on sheets, not parameter.
* [Roth pole-free unit torus](absolute_shtuka_roth_pole_free_torus_tangent_exact_polynomial_cost_20261215.md): character separation controls interpolation, but extending from nonzero addresses to the whole affine grid requires distinguishing zero exponent from q−1.
* [Planar Jacobian double-torus boundary fixture](../05-knowledge/results/jc2_double_torus_two_character_two_infinity_scout.out): character gluing and marked boundary places are genuine additional data. Our finite grid result does not change the characteristic-zero planar Jacobian problem.
* Peer [opposite-diagonal joint nullity law](https://github.com/eliottcassidy2000/math/commit/be0e5919048b28203ceb970fa2ecdfbf828137cc): separate shore ranks miss a joint character register; here equal dimension under shore exchange comes from a concrete bijection, not independence.

No general tower convergence, absolute shtuka construction, or open conjecture claim.