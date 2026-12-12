# The Pollock mixed simple branch fails at the second divided difference

December 12, 2026. This closes the surviving three-simple-disc branch from [the residue-degree gate](https://github.com/eliottcassidy2000/math/commit/d49ec4a514e0dbb41302d26f43538e8166ffb556), at **every denominator depth**. In the monic integral degree-nine/degree-three opposite-composition branch over \(\mathbb Q_3\), keep the two read degree caps 13 and aligned difference degree cap 11, and assume the outer reduction is \((Y-y)^3\). If the actual outer algebra is one rational root plus an unramified quadratic pair, then \(\bar u-y\) has **no simple geometric roots**. The unramified irreducible outer cubic and the branches with multiple inner discs are not closed by this argument. This is a constraint on the proposed polynomial clock, not Pollock's conjecture.

## The two readings of the same simple disc

The residue-degree gate says that a nonempty simple part in this outer case must be one irreducible cubic \(R\). Write \(k_j=3^{-b}G_j\), with \(G_j\) primitive integral. The gate already forces the same \(b>0\) and \(\bar G_2=\bar G_4\), with multiplicity **exactly two** at every root of \(R\).

Fix one root \(x\) of \(R\). Write \(\theta_0\) for the rational outer root and \(\theta_1,\theta_2\) for the conjugate pair in the unramified quadratic field. Their unique simple lifts \(t_i\) in the disc of \(x\) satisfy \(u(t_i)=\theta_i\). The rational lift \(t_0\) is in the unramified cubic field; the other two are conjugate over it by Frobenius cubed. The chart label reductions are:
* For chart 2, the rational lift has its unique rational label, while the other two have the distinct conjugate quadratic labels. Indeed if the pair had rational chart-2 labels, all three labels would be identical, imposing a triple root in the primitive reduction on this disc, contrary to exact multiplicity two.
* For chart 4, the two quadratic lifts have the same label (Frobenius cubed fixes all chart-4 labels). The rational lift must have a different label, again because three equal labels would impose multiplicity three. The chart polynomials have separable reductions, so differences of distinct labels are units.

Use the local coordinate \(Z=u(T)-\theta_0\) on this simple disc: \(u'(t_0)\) is a unit. Its inverse about \(t_0\) is an integral power series, found coefficientwise by dividing by that unit, convergent for positive valuation \(Z\). Put \(g_j(Z)=G_j(T(Z))\). They are integral over the unramified cubic field, have the same reduction, and their reduced quadratic coefficient is the same nonzero value. Indeed the first derivative of \(G_j\) vanishes in the residue disc, and its second Hasse coefficient is a unit, so composing by the inverse multiplies that coefficient in reduction by \(\bar u'(x)^{-2}\).

## The quadratic coefficient cannot descend and not descend at once

Put \(\delta_i=\theta_i-\theta_0\) for \(i=1,2\). Both have valuation \(d>0\), and \(\delta_2-\delta_1\) has valuation \(e\ge d\). All are integral unramified elements. On the three arguments \(0,\delta_1,\delta_2\), the second divided difference of an integral power series reduces to its quadratic coefficient: the monomials of degree \(>2\) contribute homogeneous expressions of positive degree in the arguments, hence vanish on reduction. Thus both divided differences are units with the **same** reduction.

For chart 4 the pair has equal values, so the divided difference is
\[
 [0,\delta_1,\delta_2]g_4
 =\frac{g_4(0)-g_4(\delta_1)}{\delta_1\delta_2}.
\]
Its numerator has valuation \(b\) and the denominator valuation \(2d\), forcing \(b=2d\). For chart 2, subtract the middle value in the Lagrange formula:
\[
 [0,\delta_1,\delta_2]g_2
 =\frac{g_2(0)-g_2(\delta_1)}{\delta_1\delta_2}
 +\frac{g_2(\delta_2)-g_2(\delta_1)}{\delta_2(\delta_2-\delta_1)}.
\]
The first term has valuation zero and the second has valuation \(d-e\). If \(e>d\), the second is strictly lower, so the sum is not integral. Therefore \(e=d\).

Now set \(\xi_i=\overline{\delta_i/3^d}\). These are nonzero distinct conjugates in \(\mathbb F_9\). Because \(b=2d\), the two divided differences reduce to the quadratic interpolation coefficients of their chart-label reductions on the three nodes \(0,\xi_1,\xi_2\). The chart-2 coefficient lies in \(\mathbb F_3\): Frobenius fixes the rational label and simultaneously interchanges the other nodes and their labels. In chart 4 the same coefficient is
\[
 \frac{\beta_0-\beta_1}{\xi_1\xi_2},
\]
where \(\beta_0,\beta_1\) are distinct roots of \(X^3+2X^2+1\) in \(\mathbb F_{27}\); see [the local chart equations](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cauchy_pollock_degree27_everywhere_local_factorization_20261211.md). The denominator is a nonzero element of \(\mathbb F_3\), but the numerator does **not** lie in \(\mathbb F_3\). Otherwise the three roots, which form one length-three Frobenius orbit, would be an arithmetic progression of step in \(\mathbb F_3^\times\) and would have sum zero. Their actual sum is \(1\). The two reduced quadratic coefficients cannot agree.

This is an obstruction at the **quadratic leading coefficient in the refined disc**, not an assertion that two equal primitive reductions must have equal first surviving digits at all global coefficients.

## Archive draws

* [Osculating tournament response fan](https://github.com/eliottcassidy2000/math/commit/70186413ce3dab28acf3ee54d18e2b6d1f56ba2a): switch from equal tangent data to the first nonzero curvature.
* [Quadratic primitive interpolation](https://github.com/eliottcassidy2000/math/commit/4f2642f0e0d6ddf642ccf64c0a15cf5d0d5e2788): use three labeled nodes to read one second coefficient even when all original reductions coincide.
* [Residue-marked Rule30 spines](https://github.com/eliottcassidy2000/math/commit/24d2a1b2d8efcb5016e8731d0f6d6b219e1fede3): when two scalar reads tie, retain the field of the first surviving read as part of the invariant.

## Finite-field replay

This checks the chart-2 interpolation coefficient for all nonrational conjugate node pairs and both label placements, and the chart-4 condition for all ordered pairs and both nonzero base-field denominator values.

```javascript
const mod=x=>(x%3+3)%3;
function ff(rel){
 const d=rel.length,q=3**d, bits=x=>Array.from({length:d},(_,i)=>Math.floor(x/3**i)%3),
 enc=a=>a.reduce((n,x,i)=>n+mod(x)*3**i,0);
 const add=(u,v)=>enc(bits(u).map((x,i)=>x+bits(v)[i]));
 const sub=(u,v)=>enc(bits(u).map((x,i)=>x-bits(v)[i]));
 const mul=(u,v)=>{let a=bits(u),b=bits(v),c=Array(2*d-1).fill(0);
  for(let i=0;i<d;i++)for(let j=0;j<d;j++)c[i+j]+=a[i]*b[j];
  for(let i=2*d-2;i>=d;i--)for(let j=0;j<d;j++)c[i-d+j]+=c[i]*rel[j];
  return enc(c.slice(0,d));
 };
 const pow=(x,n)=>{let r=1;while(n){if(n%2)r=mul(r,x);x=mul(x,x);n>>=1;}return r;};
 const div=(x,y)=>{if(!y)throw Error("divide by zero");return mul(x,pow(y,q-2));};
 const roots=a=>Array.from({length:q},(_,x)=>x).filter(x=>a.reduceRight((r,c)=>add(mul(r,x),c),0)===0);
 return {q,add,sub,mul,pow,div,roots};
}
const A=ff([1,2]); // X^2+X+2=0
const B=ff([2,0,1]); // X^3+2X^2+1=0
const R=A.roots([1,0,1,2]), S=B.roots([2,0,1,2]);
if(R.length!==3||S.length!==3||!R.includes(2)||S.some(s=>s<3))throw Error("root sets");
let counts=[0,0];
for(let x=3;x<A.q;x++)for(let alpha of R.filter(a=>a>=3)){
 const y=A.pow(x,3), beta=A.pow(alpha,3);
 const a=A.div(A.sub(A.div(A.sub(alpha,2),x),A.div(A.sub(beta,2),y)),A.sub(x,y));
 if(a>=3)throw Error("chart 2 coefficient");counts[0]++;
}
for(let beta of S)for(let gamma of S)if(beta!==gamma)for(let n of [1,2]){
 if(B.div(B.sub(beta,gamma),n)<3)throw Error("chart 4 coefficient");counts[1]++;
}
console.log({R,S,counts});
```
