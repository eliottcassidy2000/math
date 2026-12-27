# Exact signed moment budget on every negative Cayley–Dickson rung

**Proved, exact rational replay.** This evaluates the leading constant and in fact every finite degree in the negative-rung continuation of [March 22 S20bl](https://github.com/eliottcassidy2000/math/commit/d6b0630f8ec51b869218b0c40748a00b65b47388), following [the finite-part moment reduction](https://github.com/eliottcassidy2000/each-problem/commit/b3b8d83b99c3ed167536fdae251091feb2cd9980). The extremizer is a square of a normalized Jacobi polynomial (or its odd weighted counterpart), not a localized Fejér approximation. No fractional-dimensional tournament or physical spin interpretation is asserted.

Let 1≤n<3/2, a=n−3/2, c=a+1/2, f(n)=Γ(a)/(√π Γ(c)), and define on real polynomials
```
L(p)=f(n)p(0)+(1/π)∫_0^1 [p(t)−p(0)]t^(a−1)(1−t)^(-1/2)dt.
```
Let V_m=min TV of real signed measures on [0,1] matching moments L(t^j), 0≤j≤m. By finite-dimensional Hahn–Banach and Riesz, V_m=||L|| on degree≤m with uniform norm. The ground rung has f(1)=0.

## Exact answer

Write m=2l+e, e∈{0,1}, b=1/2+e, and define
```
S_l(t)=P_l^(a,b−1)(1−2t) / P_l^(a,b−1)(1)
q_m(t)=(1−t)^e S_l(t)^2
K_m= a Γ(a)^2/π * Γ(l+b)Γ(l+1) /
                      [Γ(l+a+1)Γ(l+a+b)].
V_m = f(n)−2K_m.
```
At a=−1/2, l=0, e=0 interpret 1/Γ(0)=0. The norm is attained by p=2q_m−1, with L(p)=−V_m. Thus **V_m(1)=2m exactly** for all m≥0, and, for every fixed n in the stated range,
```
V_m(n) ~ [2^(1+2a) Γ(a+1)^2 / (−π a)] m^(−2a).
```
In particular the full leading coefficient is explicit, including n=1 where it equals 2.

## Proof of the minimum by positive-polynomial decomposition

If |p|≤1, put q=(p+1)/2. Then 0≤q≤1 and the Markov–Lukács representation on [0,1] gives
```
m=2l:   q=A²+t(1−t) B², deg A≤l, deg B≤l−1;
m=2l+1: q=(1−t)A²+t B², deg A,deg B≤l.
```
The second summand has nonnegative L, since it vanishes at 0 and the integration density off 0 is positive. Write A=u S_l+t C where u=A(0), deg C≤l−1. Orthogonality for the positive Jacobi weight t^a(1−t)^(b−1) gives
```
L((1−t)^e A²)=u² L(q_m)+L(t²(1−t)^e C²) ≥ u² L(q_m).
```
Also L(q_m)=L((1−t)^e S_l): their difference is (1−t)^e S_l(S_l−1), and (S_l−1)/t has degree≤l−1. It follows from the gamma evaluation below that K_m=L(q_m)<0 except the trivial ground degree zero. Since u²=q(0)≤1, L(q)≥K_m. Consequently L(p)≥2K_m−f(n); by the symmetry p→−p this is the desired upper bound on |L(p)|.

The witness is actually feasible. Put y=√(1−t) and G_m(y)=y^e S_l(1−y²). It is the normalized Gegenbauer polynomial of degree m with parameter λ=a+1/2≥0 (the λ=0 limit is Chebyshev). Indeed its orthogonality on [−1,1] for (1−y²)^a follows by parity and the substitution t=1−y². It satisfies the classical Gegenbauer differential equation
```
(1−y²)G''−(2λ+1)yG'+m(m+2λ)G=0, G(1)=1.
```
For m≥1 the energy G²+(1−y²)G'²/[m(m+2λ)] has derivative 4λ y G'²/[m(m+2λ)]. On [0,1] this is nonnegative and the energy at 1 is 1. Hence |G|≤1, strictly inside [0,1) when λ>0. Therefore 0≤q_m=G_m²≤1 and p attains the bound. Degree zero is immediate.

For the gamma evaluation use Rodrigues' formula
```
S_l(t)= [t^a(1−t)^(b−1)(a+1)_l]^(-1)
          (d/dt)^l[t^(l+a)(1−t)^(l+b−1)].
```
First take a>0, so L((1−t)^e S_l) is the ordinary beta integral divided by π. Integrating by parts l times with the factor t^(−1) gives l! B(a,l+b)/(π(a+1)_l). Continue analytically across a=0 by the defining finite-part subtraction (both sides meromorphic there), yielding K_m as displayed. This also follows from the terminating Pfaff–Saalschütz identity. Gamma ratio asymptotics give K_m ~ aΓ(a)^2 l^(−2a)/π, including both parities. At a=−1/2, K_m=−m exactly, with f=0.

Classical identities: [DLMF Jacobi/ultraspherical definitions](https://dlmf.nist.gov/18.3), [differential equations](https://dlmf.nist.gov/18.8), [Rodrigues formula](https://dlmf.nist.gov/18.5), [balanced sum](https://dlmf.nist.gov/16.4); the positive-polynomial representation is the classical Markov–Lukács theorem (see [Szegő, Orthogonal Polynomials](https://people.math.osu.edu/nevai.1/AT/SZEGO/szego%3Dszego1975%3Dops%3DOCR.pdf)).

## Exact signed quadrature and uniqueness

Let ν have density t^a(1−t)^(-1/2)/π. For even m=2l≥2, use l-node Gaussian quadrature for ν at the zeros of S_l, exact through degree 2l−1. For odd m=2l+1, use the Radau formula for ν with endpoint 1 and the l zeros of S_l (now orthogonal for (1−t)ν), exact through degree 2l. To verify directly, divide a polynomial by the node polynomial S_l or (t−1)S_l; the quotient term integrates to zero by orthogonality, and interpolation evaluates the remainder. Every weight ω_j is strictly positive by applying exactness to the squared Lagrange cardinal polynomial (degree 2l−2 or 2l).

A measure matching the signed moments is therefore
```
μ_m=(f(n)−Σ_j ω_j/t_j) δ_0 + Σ_j(ω_j/t_j) δ_(t_j).
```
Every t_j>0; for j≥1 the moment of μ is the quadrature value for t^(j−1) against ν. Its zero mass is strictly negative and all other masses positive; p=2q_m−1 has value +1 at 0, −1 at every quadrature node. This proves equality in the total variation bound and gives a literal support bank of 1+ceil(m/2) sites. For λ>0 only 0 has q_m=1; the q_m=0 nodes are exactly the quadrature sites. Every optimizer must be supported on these extrema with the indicated signs; the Vandermonde equations force the unique measure. For λ=0 the extremizer is Chebyshev, with m+1 extrema; the same Vandermonde argument forces the unique measure, including zero weights at unused extrema. Uniqueness is asserted for m≥1. At degree zero with f<0, every nonpositive measure of mass f is optimal; with f=0 only the zero measure is optimal.

## Mixed MRB bulk and endpoint: exact codimension-one separation

Let w be the integrable signed MRB density from the [arcsine inertia law](https://github.com/eliottcassidy2000/math/blob/dfab5d0e7517e9d3114f5345c1d9ddc934cd612d/research/riemann-mrb-hankel-inertia-arcsine-sign-law.md). Consider M(p)=A L(p)+∫p w dt for A>0. The norm changes by at most ∫|w| from A V_m, so the exact leading coefficient simply scales by A. In contrast, the negative inertia of the mixed form M(uv) is not the old MRB inertia plus one. Restrict to p=tq: the finite part becomes an ordinary signed density
```
t² [w(t)+ A t^(a−1)(1−t)^(-1/2)/π].
```
This density is integrable. The restricted block has codimension one. By interlacing, for each size the positive and negative counts of the full form differ from the respective restricted counts by 0 or 1; if that block is invertible the missing sign is exactly the sign of its scalar Schur complement in a basis starting with 1 and then t,t²,… . Its limiting inertia fractions are the arcsine measures of the sign sets of the *combined* density, by the same cosine-compression proof as the archived MRB law. The bracket is real analytic on (0,1) and positive near 1 (MRB is positive there), so the zero set has zero measure. This yields an exact finite endpoint rank budget and a bulk limiting law without falsely adding two inertias. Negative bulk can be erased by the positive continuation density.

## Independent rational replay

For rational a from −1/2 to 0 (excluded), even denominators 2 through 24, m=1 through 20, the program checks all l orthogonal moments, square versus linear value, and the closed ratio K_m/f(n) (ground rung separately in physical normalization). Counts 10,920 exact rational equalities. For n=5/4, m=1..6, V_m/|f(n)| = 3, 13/3, 27/5, 221/35, 449/63, 1817/231.

```javascript
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a}
class F{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);let g=gcd(n,d);this.n=n/g*(d<0n?-1n:1n);this.d=d/g*(d<0n?-1n:1n)}add(b){return new F(this.n*b.d+b.n*this.d,this.d*b.d)}mul(b){return new F(this.n*b.n,this.d*b.d)}div(b){return new F(this.n*b.d,this.d*b.n)}sub(b){return this.add(new F(-b.n,b.d))}eq(b){return this.n===b.n&&this.d===b.d}str(){return this.n+'/'+this.d}}
function replay(){let count=0,examples=[];for(let den=2;den<=24;den+=2){for(let num=-den/2;num<0;num++){let a=new F(num,den),c=a.add(new F(1,2)),endpoint=c.n===0n,M=[new F(endpoint?0:1)];if(endpoint)M.push(new F(1));for(let j=M.length-1;j<42;j++)M.push(M[j].mul(a.add(new F(j))).div(c.add(new F(j))));for(let m=1;m<=20;m++){let l=m>>1,o=m%2,b=new F(1+2*o,2),S=[new F(1)];for(let j=0;j<l;j++)S.push(S[j].mul(new F(j-l)).mul(a.add(b).add(new F(l+j))).div(a.add(new F(j+1))).div(new F(j+1)));function L(P,shift=0){return P.reduce((v,z,i)=>v.add(z.mul(o?M[i+shift].sub(M[i+shift+1]):M[i+shift])),new F(0))}for(let j=1;j<=l;j++){if(L(S,j).n!==0n)throw Error('orthogonality');count++}let SS=Array.from({length:2*l+1},()=>new F(0));for(let i=0;i<=l;i++)for(let j=0;j<=l;j++)SS[i+j]=SS[i+j].add(S[i].mul(S[j]));if(!L(S).eq(L(SS)))throw Error('square');count++;let prod;if(endpoint){prod=new F(-m);}else{prod=o?new F(1,2).div(c):new F(1);for(let j=0;j<l;j++)prod=prod.mul(b.add(new F(j))).mul(new F(j+1)).div(a.add(new F(j+1))).div(a.add(b).add(new F(j)));}if(!L(SS).eq(prod))throw Error('formula '+num+' '+den+' '+m+' '+L(SS).str()+' '+prod.str());count++;if(den===4&&num===-1&&m<=6)examples.push([m,L(SS).str(),L(SS).mul(new F(2)).sub(M[0]).str()]);}}}return {count,examples}}
console.log(replay());
```

Archive triangulation: [THM-3065](https://github.com/eliottcassidy2000/math/blob/dfab5d0e7517e9d3114f5345c1d9ddc934cd612d/01-canon/theorems/THM-3065-reciprocal-beta-gap-contiguous-hankel-wall.md) explains the reciprocal-beta rank wall, [S359 Fejér root-sign synthesis](https://github.com/eliottcassidy2000/math/blob/dfab5d0e7517e9d3114f5345c1d9ddc934cd612d/07-reflections/fejer-root-sign-phase-synthesis.md) supplies angular localization but is not the extremizer, and the MRB arcsine inertia law distinguishes a signed bulk from the single endpoint defect. The actual bridge is positive polynomial factorization plus named quadrature nodes, not a dimensional analogy.

## Exact beta-binomial frequency equilibrium and a simpler one-line norm

Put λ=a+1/2=n−1. When λ>0 the Gegenbauer generating function factors as (1−ze^{iφ})^(−λ)(1−ze^(−iφ))^(−λ), giving the exact normalized frequency coefficients
```
u_j = [(λ)_j (λ)_(m−j)/(j!(m−j)!)] / [(2λ)_m/m!], 0≤j≤m.
q_m(sin²(θ/2))=|Σ_j u_j exp(ijθ)|².
```
All weights are positive, and their sum is 1 by the binomial convolution. Equivalently these are the beta-binomial probabilities obtained by first drawing X~Beta(λ,λ) and then J|X~Binomial(m,X). They converge after scaling j/m to the beta equilibrium; the exact bandlimited dual limit is 2|E exp(iuX)|²−1. At λ=0 the weights limit to two equal endpoint atoms for m≥1. The full positive frequency bank and the sparse signed quadrature bank are distinct mathematical objects.

The finite Gamma cosine multiplier has a particularly compact formula. Expand cos(kθ) as the terminating hypergeometric polynomial 2F1(−k,k;1/2;t) at t=sin²(θ/2); its L value divided by f(n) is the balanced 3F2(−k,k,a;1/2,λ;1) = (1−λ)_k/(λ)_k. Write R_k for this ratio. The distance kernel d_k=f(n)(1−R_k) has the positive angular integral of 1−cos(kθ), thus is conditionally negative definite, strictly on nonzero zero-sum finite vectors. The frequency probability u maximizes its energy by the already proved exact polynomial norm. Since u has full support, its potential is constant (differentiate under the mass constraint). Evaluating at endpoint i=0 gives a literal convolution:
```
Σ_j u_j R_|i−j| = Σ_j u_j R_j
                 = (1)_m/(2λ)_m,     every i=0,…,m.
```
The last equality cancels (λ)_j and convolves (1−λ)_j with (λ)_(m−j). Constant potential plus strict conditional negative definiteness identifies the unique grid equilibrium even among complex vectors of fixed total; no assertion about the distinct pure multiplier |k|^s at finite mesh is needed. Thus the entire norm collapses to
```
V_m(n)=|f(n)| [2 m!/(2n−2)_m − 1],       1<n<3/2.
```
For fixed n in that open interval the finer expansion is V_m=2|f(n)|Γ(2λ)m^(1−2λ)−|f(n)|+O_n(m^(−2λ)); the residual tends to the negative constant −|f(n)|. Duplication and reflection reduce the leading coefficient to the earlier gamma expression. At n=1 the continuous limit is 2m for m≥1.

Direct exact check of the frequency equilibrium identity on rational λ with denominators 3…16, m=1…18: 11,592 rational equalities, including each row of each grid and normalization. Run in the same cell as the previous fraction class:
```javascript
function equilibriumReplay(){let count=0;for(let d=3;d<=16;d++)for(let v=1;2*v<d;v++){let z=new F(v,d),R=[new F(1)],A=[new F(1)],B=[new F(1)];for(let j=0;j<18;j++){R.push(R[j].mul(new F(j+1).sub(z)).div(z.add(new F(j))));A.push(A[j].mul(z.add(new F(j))).div(new F(j+1)));B.push(B[j].mul(z.mul(new F(2)).add(new F(j))).div(new F(j+1)));}
for(let m=1;m<=18;m++){let u=A.slice(0,m+1).map((x,j)=>x.mul(A[m-j]).div(B[m]));if(!u.reduce((x,y)=>x.add(y),new F(0)).eq(new F(1)))throw Error('mass');count++;for(let i=0;i<=m;i++){let p=u.reduce((x,y,j)=>x.add(y.mul(R[Math.abs(i-j)])),new F(0));if(!p.eq(new F(1).div(B[m])))throw Error('potential');count++}}}return count}
console.log(equilibriumReplay())
```


## Read each signed atomic weight directly from the frequency factor

Use a single symmetric m-node Gaussian rule in y for (1−y²)^a dy/π, with normalized node polynomial G_m(y)=C_m^λ(y)/C_m^λ(1) (Chebyshev limit at λ=0). Push paired roots ±y into t=1−y², counting multiplicity r_j=2 for y>0 and r_j=1 for y=0. The rule integrates any polynomial of degree≤m−1 in t, since it becomes even of degree≤2m−2 in y. For the original positive ν(t), substitution t=1−y² indeed gives this symmetric measure. Standard Gaussian Jacobi weights, with the node polynomial normalized at y=1, are
```
W_i = C / [(1−y_i²) G_m'(y_i)^2],
C = 2^(2a+1) Γ(a+1)^2 m! / [π Γ(m+2a+1)] = 2a K_m.
```
(For example this follows from the Christoffel–Darboux kernel normalization and the Jacobi derivative identity; [DLMF Gaussian quadrature](https://dlmf.nist.gov/3.5) and [Jacobi norm](https://dlmf.nist.gov/18.3).) These are for m≥1. Dividing by t after the pushforward gives the positive signed atom
```
μ_j = r_j C/[t_j² G_m'(y_j)^2].
μ_0 = K_m,                 Σ_{j>0} μ_j=f(n)−K_m.
```
The endpoint identity follows at once from L(q_m)=K_m since q_m=1 at 0 and zero at all positive atoms. Since U(θ)=Σu_j exp(ijθ)=exp(imθ/2) G_m(cos(θ/2)), its derivative at a zero θ_j is −exp(imθ_j/2)√t_j G_m'(y_j)/2. Thus equivalently
```
μ_j = r_j C/[4 t_j |U'(θ_j)|²].
```
This is an exact frequency-to-physical read of every individual weight; it requires the zero location and derivative, not just the spectrum magnitude moments or total variation. At λ=0, e.g. m=2, the formula gives positive mass 2 at t=1/2 and negative mass −2 at 0. At m=1 it gives the positive mass f(n+1), located at 1, with endpoint f(n)−f(n+1). These checks include the two degenerate ground cases.
