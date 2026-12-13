# Ternary zero-mask invariance: the quartic-gradient escape

The [prime-field classification](https://github.com/eliottcassidy2000/math/blob/8a1f7231c85110d8a19070198d2d128e6a567040/research/fermat_translation_invariant_seam_cubic_quadratic_20261213.md) assumed that common translations preserve each full scalar edge label. Here let p=3 and require only that the zero/nonzero flag for each direction be preserved. The assumptions really differ. We classify the linear space of covector fields that pass the necessary along-line constraints, reduce the remaining test to rank-one quadratics, and give explicit zero-mask-invariant fields with non-invariant scalar labels.

## From a three-edge line to a normal form

Write E(x,x+d)=d·(z(x+d)−z(x)). Along a three-point line the three labels sum to zero. If they are all nonzero, they lie in {1,−1}, and in F₃ the sum can be zero only if all three agree. If the entire line is zero, the labels also agree. Therefore zero-mask invariance implies that t↦d·z(x+td) is affine on every line. Call such a covector field line-affine. This is weaker than zero-mask invariance because different parallel lines can have different slopes.

Write each z_i in its unique reduced polynomial representative with exponents at most two. The line equation is
```
sum_{t in F3} d·z(x+t d) = 0.
```
In direction e_i it first forces the x_i exponent of z_i to be at most one. The remaining equations now separate by multidegree λ, whose entries belong to {0,1,2}. In the λ block, the unknowns are the coefficients c_i of x^(λ−e_i) in z_i for indices with λ_i>0. Since x and d never have exponent >2 in the line equation, every coefficient comparison is valid as a comparison of reduced polynomials. For γ≤λ of odd total ≥3, compare the coefficient of x^(λ−γ)d^γ. In the term from component i, the t-exponent is |γ|−1; its sum over t is −1. The binomial factors are a common nonzero product times γ_i/λ_i (zero when γ_i=0). Hence, writing a_i=c_i/λ_i, precisely the equations are Σ_i γ_i a_i=0 for all such γ.

- |λ|≤2: no constraint beyond the reduced-polynomial convention (all affine terms).
- |λ|=3: the equation is Σ_i c_i=0 (quadratic terms).
- |λ|=4: all a_i are equal (the gradient of a reduced homogeneous quartic monomial).
- |λ|≥5: all a_i vanish.

For the last two assertions, if an entry equals two, use γ=2e_i+e_j against each other index j. If all entries are one, comparing triples differing in one index gives equality of all a_i. A γ of weight five then gives 5a_i=0, so kills the common value whenever |λ|≥5.

Thus the exact line-affine normal form is z=b+Lx+z₂+∇P₄, with the indicated quadratic constraints and P₄ any reduced homogeneous quartic. Its dimension is r(r+1)+r(r−1)+2 binom(r,3)+binom(r,2)+r binom(r−1,2)+binom(r,4). The respective dimensions for r=1,2,3,4 are 2,9,26,59. This identifies directions where a cubic covector field can survive even though the full-scalar-invariance theorem allowed only affine covector fields at odd p.

## The exact remaining test

For a fixed d, center the pair at w=(x+y)/2 and let the edge scalar be H_d(w). The normal form above makes H_d quadratic in w. Its components are the homogeneous quadratic D_d²P₄(w), a linear form contributed by z₂, and the constant Q(d)+P₄(d), where Q(d)=dᵗLd. This follows by subtracting values at w±d/2; for the quartic-gradient term at w=0, Euler’s homogeneous identity gives d·∇P₄(d)=4P₄(d)=P₄(d) in F₃.

The zero flag is uniform for this d precisely if H_d is zero identically or never zero. A nonzero constant works. Otherwise, an F₃ quadratic can be nowhere zero only if its homogeneous part has rank one, the linear form is in the span of that rank-one coordinate, and, after completing the square, H_d=a(ℓ(w)^2+1) for a≠0. Indeed a linear term on a radical direction takes all three values. With no such term, complete the square; rank at least two already takes all three values (one diagonal variable contributes {0,a}; two nonzero coefficients give the entire field). For rank one the two possible values of the square are 0 and 1, which gives the stated constant test. This is a necessary and sufficient test on the finite-field coefficients, not a classification of its remaining solutions.

## Exact non-invariant scalar witness

On the first two coordinates take Φ(x)=x₁²x₂² and z(x)=2(x₁,x₂)+∇Φ, and set all other covector entries to zero. Put J=w₁d₂−w₂d₁. The centered scalar is
```
E = 2(d₁²+d₂²) + d₁²d₂² + 2J².
```
When (d₁,d₂)=(0,0) this is zero. Otherwise the constant part is 2, so the label is 2(1+J²), which is 1 or 2 and never zero. With d=e₁, changing w₂ from zero to one changes the scalar from 2 to 1. The binary zero mask still consists of precisely nine parallel codimension-two flats, and attains the full-scalar invariant sector's optimum. This shows strict inclusion of fields and a failure of scalar recovery from invariant flags. A stronger construction below also separates the two minimum costs.

The quartic gradient is a finite ternary counterpart to a loss between marked scalar data and an unmarked edge summary. It does not furnish an analytic absolute-shtuka object.

## A 27-row zero-error board: the weak minimum really differs

Add one coordinate and one quadratic term to the previous example:
```
z(x₁,x₂,x₃) = 2x + ∇(x₁²x₂²) + (−x₂x₃, x₁x₃, 0).
```
Use the same J=w₁d₂−w₂d₁. The added quadratic term contributes precisely d₃ J: the two terms involving w₃ cancel. The centered scalar is therefore
```
E = 2(d₁²+d₂²+d₃²) + d₁²d₂² + 2J² + d₃ J.
```
If (d₁,d₂)≠(0,0), this is 2(1+(J+d₃)²), which never vanishes. If (d₁,d₂)=(0,0) but d₃≠0, the scalar is 2d₃², again nonzero. Thus every one of the 351 unordered edges of the 27-row board is good. It is an explicit construction, and optimal even without any invariance condition. In contrast the full-scalar invariant ternary sector has minimum 27 errors at 27 rows. For every r≥3 the projection onto these three coordinates gives a translation-invariant zero mask with 27 parallel codimension-three fibers and at most (q/2)(q/27−1) zero edges, strictly below the full-scalar invariant minimum. No lower bound of that form is asserted for r>3.

## Exact replay

This checks the normal-form dimension by eliminating the actual line system for ranks 1–4, tests every ordered pair of the lifted two-coordinate witness, and checks all 351 unordered edges of the three-coordinate witness.

```js

const mod=n=>(n%3+3)%3;
const dgs=(n,r)=>Array.from({length:r},()=>{let a=n%3;n=(n-a)/3;return a});
const id=v=>v.reduceRight((a,b)=>3*a+b,0);
const comb=(n,k)=>{let a=1;for(let j=1;j<=k;j++)a=a*(n-j+1)/j;return a;};
for(let r=1;r<=4;r++){
 const q=3**r,X=Array.from({length:q},(_,i)=>dgs(i,r)),N=r*q,P=Array(N), 
  add=(x,d,t)=>id(x.map((a,i)=>mod(a+t*d[i])));
 let rank=0;
 for(let i=1;i<q;i++) {
  let d=X[i];if(d.find(Boolean)===2)continue;
  for(const x of X) {
   const a=new Uint8Array(N);
   for(const t of [0,1,2]){const j=add(x,d,t)*r;for(let k=0;k<r;k++)a[j+k]=d[k];}
   for(let j=0;j<N;j++)if(a[j]){
    if(!P[j]){if(a[j]===2)for(let k=j;k<N;k++)a[k]=mod(2*a[k]);P[j]=a;rank++;break;}
    const b=a[j];for(let k=j;k<N;k++)a[k]=mod(a[k]-b*P[j][k]);
   }
  }
 }
 const dim=r*(r+1)+r*(r-1)+2*comb(r,3)+comb(r,2)+r*comb(r-1,2)+comb(r,4);
 if(N-rank!==dim)throw Error([r,N-rank,dim]);
}
const z=([a,b,...c])=>[mod(2*a+2*a*b*b),mod(2*b+2*a*a*b),...c.map(()=>0)];
const I=Array.from({length:27},(_,i)=>dgs(i,3));
for(const x of I)for(const y of I){
 const za=z(x),zb=z(y),d=y.map((b,j)=>mod(b-x[j]));
 const e=mod(d.reduce((v,dj,j)=>v+dj*(zb[j]-za[j]),0)), w=x.map((a,j)=>mod(2*(a+y[j])));
 const D=mod(w[0]*d[1]-w[1]*d[0]);
 if(e!==((d[0]||d[1])?mod(2*(1+D*D)):0))throw Error([x,y,e]);
}


const z27=([a,b,c])=>[mod(2*a+2*a*b*b-b*c),mod(2*b+2*a*a*b+a*c),mod(2*c)];
let pairs=0;
for(let i=0;i<I.length;i++)for(let j=0;j<i;j++){
 const x=I[i],y=I[j],za=z27(x),zb=z27(y),
       d=y.map((b,k)=>mod(b-x[k])),w=x.map((a,k)=>mod(2*(a+y[k]))),J=mod(w[0]*d[1]-w[1]*d[0]);
 const value=mod(d.reduce((v,b,k)=>v+b*(zb[k]-za[k]),0));
 if(value===0||value!==((d[0]||d[1])?mod(2*(1+(J+d[2])**2)):2))throw Error([x,y,value]);
 pairs++;
}
if(pairs!==351)throw Error(pairs);
```
