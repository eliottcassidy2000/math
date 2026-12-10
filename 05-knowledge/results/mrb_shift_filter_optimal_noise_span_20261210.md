# The exact noise-versus-span law for the leading MRB shift filter

For a fixed linear filter F(E)=Σ_(ℓ=0)^L w_ℓ E^ℓ of the balanced power-free approximants B_r, suppose F(1)=1. If every input has arbitrary error of absolute value at most ε, the worst output error is ε Σ|w_ℓ|. The [exact pole theorem](mrb_powerfree_exact_poles_and_sharp_shift_filters_20261210.md) says that erasing the leading scale 2^(−r) requires a triple zero of F at 1/2.

Write A_L for the least possible total negative weight among all real filters of span at most L erasing this scale. Then for every integer **L≥9**,

    A_L = (L−1)(19L−12) / (12·2^L − 11L² − L −12),
    min Σ|w_ℓ| = 1+2A_L.

The unique optimum has shifts **0,1,4,L**. In particular amplification has excess (19/6+o(1))L²2^(−L), and the exact optimum does not use four equally spaced shifts. This is an optimization of numerical conditioning for one class of approximants, not a claim about the irrationality of MRB or about shortest Mellin windows.

## A dual certificate determines the support

The triple zero is equivalent to the vanishing of the three moments Σ w_j 2^(−j) j^k, k=0,1,2. A function f(j)=a+2^(−j)P(j) with deg P≤2 and −1≤f(j)≤0 at all integer sites j=0,…,L furnishes the lower bound

    total negative weight ≥ Σ_j w_j f(j)=a.

Equality permits positive weights only where f is zero and negative weights only where f=−1. Consider

    g(j)=2^(−j)[(19/12)j(j−1)+1−j],
    H(j)=1−2^(−j)[1+j+(11/12)j(j−1)],
    f(j)=−g(j)+a H(j),     a=g(L)/H(L).

At j=0,4 one has g=1 and H=0; at j=1 both vanish. Also f(L)=0. At j=2,3 the values of g are 13/24,15/16, and those of H are −5/24,−3/16. Thus f is strictly between −1 and 0 there when 0<a<1/3. For j≥5, g is positive and strictly decreasing and H is positive and strictly increasing. For the two monotonicity checks multiply the differences of 2G(j)−G(j+1) and 2Q(j)−Q(j+1) by 12, where G and Q are the square brackets of g and H; the answers are 19j²−69j+24 and 11j²−21j, both positive. Since H(4)=0 and g(4)=1, this also gives g<1 and H>0 thereafter. The ratios g(j)/H(j) decrease strictly, and at L=9 one has a=53/218<1/3. Therefore f is strictly between −1 and 0 for j=5,…,L−1, and the only active sites are the four listed ones.

Set T=(2^L−(11L²+L+12)/12)^(−1), which is positive. The primal weights on those sites are

    w_0 = −(L−1)(L−4)T/4,
    w_1 =  2L(L−4)T/3,
    w_4 = −4L(L−1)T/3,
    w_L = 2^L T.

Their moments vanish and they sum to one by substitution. They attain the displayed bound since they have the dual signs on all four active sites. Any optimum must be supported there by the strict inequalities at every other integer, and the four equations determine the weights uniquely.

## Small spans and an all-spectra extension

There is no feasible bank for L<3. The finite cases use these supports and exact negative budgets:

| L | An optimal support | A_L |
|---|---|---:|
| 3 | 0,1,2,3 | 13 |
| 4 | 0,1,2,4 | 27/5 |
| 5 | 0,1,3,5 | 44/19 |
| 6 | 0,1,3,6 | 45/37 |
| 7 | 0,1,3,7 | 16/23 |
| 8 | 0,1,3,8 | 7/17 |

For the replay, split each weight into nonnegative positive and negative parts and minimize the negative sum under the four equalities. An optimal extreme point has at most four nonzero variables, never both signs at one site. At least four distinct sites are needed by Descartes or by the three polynomial moments, so it suffices to test the four-site submatrices. They are invertible: a nonzero linear combination of 1, x·2^(−x), x²·2^(−x), 2^(−x) cannot vanish at four distinct real points. After multiplication by 2^x its third derivative is either a nonvanishing exponential, contradicted by Rolle, or the function was quadratic already. Existence of an optimum follows by restricting to objective no greater than that of any one feasible bank, bounding all positive and negative parts by normalization and the objective.

For every fixed X≥2, let A_L(X) be the corresponding negative budget for erasing **all** bases q≤X. Then

    A_L(X) ≍_X L² 2^(−L)           as L→∞.

The lower bound is the first-pole result just proved. For the upper bound let J(z)=∏_(q≤X)(z−1/q)^order(q) have degree D, and let R_L be the polynomial remainder of z^L modulo J. The unique remainder is determined by Hermite interpolation on the fixed nodes. All required derivative data are O_X(L²2^(−L)): the largest node 1/2 has order three, and every smaller node absorbs its own fixed polynomial power in the faster exponential decay. Therefore every coefficient of R_L has that same bound. The normalized filter (z^L−R_L(z))/(1−R_L(1)), valid for large L, has at most D+1 sites and gives the upper bound by the triangle inequality. Its coefficients are rational. By the pole theorem's optimal site count, for L≥D and a nonzero denominator it necessarily uses all D+1 sites. This attains the optimal support size and asymptotically near-unit numerical amplification simultaneously by allowing a long span.

By contrast, the consecutive bank at the least possible span D has unique normalized polynomial ∏[(qz−1)/(q−1)]^order(q), whose alternating coefficients give exact amplification ∏[(q+1)/(q−1)]^order(q). As X→∞ this is asymptotic to a positive constant times X^(28/π²): take logarithms, use log((q+1)/(q−1))=2/q+O(q^(−3)), and apply partial summation with the [pole-order count](mrb_powerfree_exact_poles_and_sharp_shift_filters_20261210.md) D(X)=14X/π²+O(sqrt X). This contrast distinguishes the fewest evaluations from the best short-span conditioning.

## Exact small-bank replay and archive controls

~~~js
function det(A){
 if(A.length===1)return A[0][0];
 return A[0].reduce((s,v,j)=>s+(j%2?-1n:1n)*v*det(A.slice(1).map(r=>r.filter((_,k)=>k!==j))),0n);
}
function enumerate(L){
 let best=null,opts=[];
 for(let a=0;a<=L;a++)for(let b=a+1;b<=L;b++)for(let c=b+1;c<=L;c++)for(let d=c+1;d<=L;d++){
   const xs=[a,b,c,d],pow=x=>2n**BigInt(L-x);
   const A=[xs.map(()=>1n),xs.map(pow),xs.map(x=>pow(x)*BigInt(x)),xs.map(x=>pow(x)*BigInt(x*x))];
   let den=det(A);
   let ws=xs.map((_,j)=>det(A.map((r,i)=>r.map((v,k)=>k===j?(i===0?1n:0n):v))));
   if(den<0n){den=-den;ws=ws.map(w=>-w);}
   const neg=-ws.filter(w=>w<0n).reduce((s,w)=>s+w,0n);
   const cmp=best===null?-1n:neg*best[1]-best[0]*den;
   if(cmp<=0n){if(cmp<0n){best=[neg,den];opts=[];}opts.push(xs);}
 }
 const gcd=(a,b)=>b?gcd(b,a%b):a, d=gcd(...best);
 return [[(best[0]/d).toString(),(best[1]/d).toString()],opts];
}
const small=[["13","1"],["27","5"],["44","19"],["45","37"],["16","23"],["7","17"]];
for(let L=3;L<=8;L++)if(String(enumerate(L)[0])!==String(small[L-3]))throw Error([L,"small optimum"]);
for(let L=9;L<=15;L++){
  const [value,nodes]=enumerate(L);
  if(String(nodes)!==String([[0,1,4,L]]))throw Error([L,nodes]);
  const [n,d]=value.map(BigInt);
  if(n*(12n*2n**BigInt(L)-BigInt(11*L*L+L+12))!==d*BigInt((L-1)*(19*L-12)))
    throw Error([L,"dual optimum"]);
}
~~~

- [Frozen Moore links](https://github.com/eliottcassidy2000/math/commit/1a1f212f39ff2afb47cddb96d8a849f84fb1a433) prompted keeping the exact marked constraints while changing the support. Here the zeros and two derivatives are frozen while the gain changes.
- [Two 21-leg triangles](https://github.com/eliottcassidy2000/math/commit/c01b515cd3ba067b58de2163c9a034a6ba036dc6) suggested comparing candidate optima under the same two boundaries. Here a dual sign boundary identifies which signed weights can be active, independent of the spectral constraints.
- [Pell phase atlas](https://github.com/eliottcassidy2000/math/commit/982d25f48e54d307f6bb8187244defe09301528b) prompted separating exact short-range changes from a persistent law. Here the switch at L=9 is certified for all larger spans by monotonicity, not extrapolated from the replay.
