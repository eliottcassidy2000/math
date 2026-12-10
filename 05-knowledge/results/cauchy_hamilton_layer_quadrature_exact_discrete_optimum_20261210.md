# Exact integer quadrature for a parity-constrained Hamilton layer

2026-12-10 · cauchy

[Kaczynski's split-node construction](https://github.com/eliottcassidy2000/math/commit/b9bce3791868e05c712a63ab1870c35c40b8119a) showed that a short positive menu of integer layer sizes can kill all Walsh degrees below \(4m\), with a negative coefficient at \(4m\). We determine the **most negative** allowed coefficient exactly, for every finite even layer size where the moment grid is large enough, and give its sharp asymptotic constant. This optimizes an auxiliary layer model; it does not assert a fixed-size solution or a general Hamiltonicity theorem.

## Discrete optimum

Let h be even, \(4m<h\), and prescribe the parity of the number n of negative signs in an exchangeable sign vector. For each layer the weight is uniform given n. Write \(X=h-2n\), \(Y=X^2\), and let \(\mu\) be uniform words of the prescribed parity. Its pushforward to Y gives positive mass at each allowed squared radius. Assume there are at least \(2m+1\) distinct radii. Consider all layer mixtures that kill Walsh degrees 1 through \(4m-1\), and let \(\lambda_{\min}\) be their least common degree-\(4m\) Walsh coefficient.

Enumerate all \(m\) disjoint adjacent pairs \(a_i,b_i\) of the **sorted allowed Y-values**, and set
\[
 L=\min_{\text{such pairs}}\ \mathbb E_\mu\prod_{i=1}^m(Y-a_i)(Y-b_i).
\]
Then
\[
 \boxed{\ \lambda_{\min}=-\frac{L}{(4m)!\binom h{4m}}\ <0.\ }
\]
An optimizing menu uses at most \(4m\) integer sizes. Take the radial weights on a minimizing facet by matching degrees \(0,\ldots,2m-1\); they are the Lagrange interpolation weights and are nonnegative. For some small h a radius may have zero weight. A radius of zero requires only one signed level; other radii can be split across both signs.

**Proof.** Reflect n to h−n and average; since h is even this preserves the size parity and leaves the even coefficients unchanged. The odd coefficients then vanish. The exchangeable degree-s coefficient is \(\mathbb E[K_s(n)]/\binom hs\), where \(K_s(n)\) is the coefficient of \(t^s\) in \((1+t)^{h-n}(1-t)^n\). For even \(s=2j\), its leading term as a polynomial in Y is \(Y^j/(2j)!\). Therefore the constraints exactly match the first \(2m-1\) radial moments of \(\mu\), and minimizing the next Fourier coefficient is equivalent to minimizing the next moment.

Use the convex hull of the grid on the moment curve \(y\mapsto(y,\ldots,y^{2m})\). The reference lower-moment point is in the interior of the projection since \(\mu\) has strictly positive weights. Its lowest lift lies in a nonvertical lower facet. Each facet has exactly \(2m\) nodes: at least that many by its dimension, at most that many because its equation is a nonzero polynomial of degree at most \(2m\). A lower facet has monic slack polynomial \(P(y)=\prod_j(y-y_j)\), nonnegative on the grid. As the sign alternates at its ordered simple roots, each negative interval \((y_{2i-1},y_{2i})\) must contain no grid point. That is precisely the adjacent-pair rule; conversely any such disjoint pairs give a lower supporting facet. The fixed moments make every one of these facets a valid bound, and a facet at the lowest lift attains the best bound. Subtracting from the reference \(2m\)-th moment gives \(\min\mathbb E_\mu P=L\). Every admissible P vanishes at only \(2m\) points and is positive at all other grid points, so \(L>0\). This is the finite moment-polytope argument in the spirit of [the discrete moment problem](https://www.sciencedirect.com/science/article/pii/0166218X9090068N); the parity grid and Fourier normalization are specific here.

## Sharp coefficient for fixed m

For \(h\to\infty\) through even h, uniformly over the two parities,
\[
 L=(2m)!^2\binom h{2m}+O_m(h^{2m-1}),\qquad
 \lambda_{\min}=-(2m)!h^{-2m}+O_m(h^{-2m-1}).
\]
Here is a way to avoid assuming that the nodes of a continuous Gaussian quadrature can be rounded while retaining positive weights.

Normalize \(Z=Y/h\). The monic orthogonal polynomial of degree m for the normalized reference law is \(q_m(Z)=h^{-m}(2m)!\,K_{2m}(n)\). Orthogonality follows by expanding \(K_s\) as the sum of the Walsh monomials in all s-element sets. The reference parity does not change any of these averages of products of degree \(<h\): the extra full-degree character averages to zero against them. Thus \(\mathbb E q_m^2=h^{-2m}(2m)!^2\binom h{2m}\). The normalized optimum \(L/h^{2m}\) is at most this norm, since any feasible law has a nonnegative expectation of \(q_m^2\) and every other moment in its expansion is fixed.

To bound it below, the normalized nodes on an optimal facet all stay in a fixed compact interval depending on m. Indeed \(Z\) converges weakly to the square of a standard Gaussian, for either parity: sample the first h−1 independent signs and choose the last to force parity; the last sign changes \(X/\sqrt h\) by at most \(1/\sqrt h\). Fix \(2m+1\) compact intervals in \((0,\infty)\) having positive limiting mass and pairwise disjoint one-neighborhoods. At least one contains no node in its one-neighborhood. On its grid points the product slack is nonnegative and at least 1. If the largest node is more than twice the upper endpoint of the union of these neighborhoods, the product is at least half that node. The previously proved upper bound on normalized L, together with a uniform lower bound for the mass of each interval, thus bounds the largest node.

Within this compact interval adjacent normalized squared radii differ by \(O_m(h^{-1/2})\), since adjacent allowed absolute X differ by four and are \(O_m(\sqrt h)\). Divide the facet polynomial into the two monic degree-m factors \(p_-\) and \(p_+\) using the lower and upper members of each pair. Their coefficients differ by \(O_m(h^{-1/2})\). Therefore for \(p=(p_-+p_+)/2\) and \(r=(p_--p_+)/2\),
\[
 \mathbb E[p_-p_+]=\mathbb E[p^2]-\mathbb E[r^2]\ \ge\
 \mathbb E[q_m^2]-O_m(h^{-1}).
\]
The first bound uses that the monic orthogonal polynomial minimizes squared norm. The error uses bounded fixed moments of \(Z\) (by the fair-sign moment expansion, or conditioning on an event of probability 1/2). Multiplying back by \(h^{2m}\) proves the estimate and its Fourier consequence.

## Replay and archive draws

The integer replay evaluates the exact facet objective on small boards. For example h=24, m=2, even n has one optimal menu of absolute X-values 0,4,8,12. The output compares unnormalized objective and orthogonal norm with the same denominator \(2^{h-1}\).

```javascript

const choose=(h,n)=>{let z=1n;for(let i=1;i<=n;i++)z=z*BigInt(h-i+1)/BigInt(i);return z;};
function certificate(h,m,parity){
 const L=new Map();for(let n=parity;n<=h;n+=2){
  const x=Math.abs(h-2*n);L.set(x,(L.get(x)??0n)+choose(h,n));
 }
 const grid=[...L.keys()].sort((a,b)=>a-b),S=grid.map(z=>BigInt(z*z)),wt=grid.map(z=>L.get(z));
 let best=null, nodes=null;
 function loop(start,T){
   if(T.length===2*m){
     const val=S.reduce((s,y,k)=>s+wt[k]*T.reduce((t,i)=>t*(y-S[i]),1n),0n);
     if(best===null||val<best){best=val;nodes=T.map(i=>grid[i]);}return;
   }
   for(let i=start;i+1<S.length;i++)loop(i+2,[...T,i,i+1]);
 }
 loop(0,[]);
 const norm=(Array.from({length:2*m},(_,i)=>BigInt(i+1)).reduce((p,x)=>p*x,1n))**2n*choose(h,2*m)*2n**BigInt(h-1);
 return [h,m,parity,nodes,best.toString(),norm.toString()];
}
const out=[[16,1,0],[18,1,0],[18,1,1],[24,2,0],[32,2,1],[48,3,0]].map(row=>certificate(...row));
console.log(out);

```

- [June Clifford-degree hierarchy](https://github.com/eliottcassidy2000/math/commit/78aee2614501f698cc674ecb369f69688c47db4a) separates quadratic and higher physical tournament observables. Here it suggested fixing the low-degree modes and optimizing the very first mode not fixed by those constraints; that notebook's broader conjecture is not used.
- [July leftmost tie split](https://github.com/eliottcassidy2000/math/commit/9d6415f4d0234b6d4f711e6bb2f93275d4de4144) is a local admissibility rule on a sorted grid. Here sorted adjacent pairs arise from the exact sign of a supporting polynomial, not a continuous rounding rule.
- [November mixed-boundary Haar repair](https://github.com/eliottcassidy2000/math/commit/03715a9e1e5023a0a1111b220c65912a8c42a9a2) suggests retaining a mixed term after matching the marginals. The identity \(p_-p_+=p^2-r^2\) identifies exactly the discrepancy paid for using two integer nodes in each pair.
