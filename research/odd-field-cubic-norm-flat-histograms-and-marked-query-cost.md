# Cubic norms hide s³ seam masks over every odd finite field

Let s be an odd prime power. There is a family of **s³ distinct binary zero masks** arising from actual scalar covector boards on s³ rows over F_s. They agree on the full scalar histogram of every named affine flat. Any two differ on exactly **s⁴(s−1) unordered pairs**. The marked recovery costs are exactly **three scalar reads** or **3(s−1) zero/nonzero reads**, even allowing adaptivity. This extends [Kantor's ternary cubic-norm family](https://github.com/eliottcassidy2000/translations/blob/fde480db39df1401d99fda2e35434efe3e17434e/additive-seam/ternary-norm-27-indistinguishable-histograms.md). It is not a claim about arbitrary hidden families or the least number of zeros in an unrestricted board.

## Covector and midpoint

Put E=F_(s³), choose c∈E with Tr(c)=1, and for b∈E set
```
z_b(x)(v)=Tr(c (x+b)(x+b)^s v^(s²)).
```
Here Tr and Norm are to F_s. This is F_s-linear in v. Write x=m+d, y=m−d with d≠0. The scalar label (z_b(x)−z_b(y))(x−y) is
```
4 Tr(c [(m+b)d^s+d(m+b)^s] d^(s²)).
```
On a fixed affine line and for a fixed nonzero length d modulo sign, the midpoint runs through all s points of that line. Shifting it by t d changes the read by 8t·Norm(d). This is nonzero slope even in odd characteristic three, since Norm(d)≠0 and Tr(c)=1. Thus each length class has one edge of each label, independently of b. Every line then has (s−1)/2 copies of each label. Every affine flat partitions its pairs by their unique affine line, so all its histograms also agree. Pullback to a larger ternary or odd-field address space through any fixed rank-three F_s quotient preserves the collision.

## Direction covectors and exact distance

A difference e of translation parameters changes the label independently of the midpoint:
```
Δ_e(d) = 4 Tr((c+c^(s²)) e d^(s+s²))
       = 4 Norm(d) Tr((c+c^(s²)) e/d).
```
The computation moves the s-th power on e through the trace via its inverse Frobenius, and uses d^(1+s+s²)=Norm(d). The factor A=c+c^(s²) is nonzero: otherwise applying the order-three inverse Frobenius successively would give c=−c, impossible since c≠0 and the characteristic is odd.

For e≠0, inversion on E* now identifies the invisible directions with the nonzero points of one trace hyperplane, exactly s²−1 vectors. Hence s² of the s²+s+1 projective directions see a change. Each has s² parallel affine lines. In each line and for each of the (s−1)/2 length classes, the unique zero edge moves to a different midpoint, contributing two changed zero flags, so the distance is s⁴(s−1). For example at s=5 the family has 125 rows, 125 masks, and pairwise distance 2,500. Every mask has s²(s³−1)/2 zero edges.

## Optimal packing and an equality test in the line-uniform quadratic subclass

Consider any full translation family on F_s³ from a quadratic covector assignment with nonzero midpoint slope on every line. For each projective direction d, the label change L_d(e) is linear in the shift e and nonzero as a functional since L_d(d) is the midpoint slope. Its projective class does not depend on the representative of d. Each active direction contributes exactly s²(s−1) changed zero flags, by the preceding line count. Over all s³−1 nonzero shifts, any one functional is nonzero on s²(s−1) shifts, so the average number of active directions is
```
(s²+s+1)·s²(s−1)/(s³−1) = s².
```
Thus the maximum possible minimum pair distance in this subclass is s⁴(s−1), attained by the norm family.

Moreover equality holds exactly when d↦[L_d] is a permutation of the projective dual directions. Indeed equality says every shift has exactly s² active directions. Write μ for the multiplicities of projective forms. Every projective line of forms annihilating a shift then has total μ=s+1. The real point-line incidence matrix of PG(2,s) has Gram sI+J, since two distinct lines meet in exactly one point, so these line sums uniquely force μ≡1. Conversely μ≡1 gives the uniform distance, as well as access to every marked equality direction. The norm formula supplies this permutation explicitly by d↦A/d after ignoring the nonzero scalar Norm(d).

## Exact marked recovery

As a function of the hidden parameter b, a marked scalar read is affine with nonzero linear part proportional to Tr(A b/d). Inversion modulo the F_s* scalars permutes projective directions, so **every projective dual direction** is available. Shifting the midpoint makes any equality value available as a marked zero flag. Thus this family realizes the full affine-hyperplane membership query model on F_s³, not only a convenient basis subset.

Three independent marked scalar labels recover b; fewer cannot convey s³ possibilities. Testing s−1 membership values in each of three basis directions gives the zero-flag upper bound. For the adaptive lower bound, take the adversary that answers “not in the hyperplane” whenever that leaves any candidates, and otherwise gives the forced answer. Forced answers do not alter the residual set. A correct terminal residual is a singleton {b₀}, so the product of the affine linear polynomials from the negative answers is zero everywhere on F_s³ except at b₀. Reduce the polynomial using X_i^s=X_i, which cannot increase total degree. By uniqueness of the representative of degree at most s−1 in each variable, the reduced product is a nonzero multiple of Π_i(1−(X_i−b₀,i)^(s−1)). Its total degree is 3(s−1). There must therefore have been at least 3(s−1) negative tests. The same lower bound holds for an always-correct randomized strategy with a guaranteed worst-case depth, by fixing its internal coins.

## A composition obstruction: direct sums do not multiply the hidden family

Put two or more independent cubic blocks on E^k, with scalar label the sum of their labels. Relative to the untranslated board, **no nonzero block translation preserves all line histograms**. In fact the same conclusion holds between any two translates, by reindexing the lines. This contrasts with pullback, which adds rows but no extra hidden parameters.

Take a nonzero component e_i of the proposed translation and a second component j. Use a direction supported only in i and j, with Norm(d_i)=1 and Norm(d_j)=−1. The original midpoint slope on this line is proportional to their sum, zero. Through the origin all original edge labels on the line are therefore zero, for every length class. Hold d_j fixed and vary d_i among norm-one elements. The functional Tr(A e_i/d_i) is nonconstant on that set: inversion permutes it, and it has size s²+s+1, larger than any affine trace hyperplane of size s². Thus at least one choice makes the new label at the selected length nonzero, irrespective of the j contribution. The original all-zero line histogram cannot survive. A cubic block's uniform line coverage is not a tensor-product or direct-sum invariant.

## Replay

The finite check builds F_(p³) at p=3,5,7, verifies the adjoint identity and direction count for every nonzero shift, and checks that every projective dual direction is addressed. It does not assume that a quadratic construction with uniform line slope exists in rank four.

```js

function test(p){
 const mod=x=>(x%p+p)%p;
 let g;
 outer:for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=1;c<p;c++)if(Array.from({length:p},(_,x)=>mod(x**3+a*x*x+b*x+c)).every(Boolean)){g=[c,b,a];break outer;}
 if(!g)throw Error("irreducible cubic");
 const n=p**3,K=u=>mod(u[0])+p*mod(u[1])+p*p*mod(u[2]);
 const D=x=>[x%p,Math.floor(x/p)%p,Math.floor(x/(p*p))];
 const plus=(a,b)=>K(D(a).map((x,i)=>x+D(b)[i]));
 function mul(a,b){let u=D(a),v=D(b),f=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)f[i+j]+=u[i]*v[j];for(let k=4;k>=3;k--)for(let i=0;i<3;i++)f[k-3+i]-=mod(f[k])*g[i];return K(f);}
 function power(x,k){let y=1;while(k){if(k&1)y=mul(y,x);x=mul(x,x);k>>=1;}return y;}
 const p1=Array.from({length:n},(_,x)=>power(x,p)),p2=p1.map(x=>p1[x]);
 const trace=x=>plus(plus(x,p1[x]),p2[x]);
 const c=Array.from({length:n},(_,x)=>x).find(x=>trace(x)===1),A=plus(c,p2[c]);
 const norm=x=>mul(mul(x,p1[x]),p2[x]);
 if(!A)throw Error("trace adjoint");
 for(let b=1;b<n;b++){
  let zeros=0;
  for(let d=1;d<n;d++){
   const dir=mul(mul(A,p1[d]),p2[d]);
   const l=trace(mul(b,dir));
   const expanded=trace(mul(c,mul(plus(mul(b,p1[d]),mul(d,p1[b])),p2[d])));
   if(l!==expanded||!norm(d))throw Error("slope");
   zeros+=l===0;
  }
  if(zeros!==p*p-1)throw Error("direction zeros");
 }
 const reps=new Set(),normal=x=>Math.min(...Array.from({length:p-1},(_,i)=>mul(x,i+1)));
 for(let d=1;d<n;d++)reps.add(normal(mul(mul(A,p1[d]),p2[d])));
 if(reps.size!==p*p+p+1)throw Error("addressability");
 return [p,n,n*(n-1)/(2*p),p**4*(p-1),reps.size];
}
console.log([3,5,7].map(test));

```
