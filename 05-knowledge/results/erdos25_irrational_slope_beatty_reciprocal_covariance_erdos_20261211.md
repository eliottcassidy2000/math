# Erdős #25: Density one for irrational proportional shifts

**PROVED, a restricted drifting-phase class.** Fix any irrational \(0<\alpha<1\). For each selected modulus \(m\in M\), take residue \(\lfloor\alpha m\rfloor\bmod m\) and activate it at \(m\) (or at any threshold bounded above by a fixed multiple of \(m\)). If \(M\) is approximable by periodic sets in upper natural-density symmetric-difference distance and has positive density, the activated union has **natural density one**. If approximation and positivity are only logarithmic, the union still has logarithmic density one. The same statements allow the regular rotation filters below. This proves density existence for these irrational drifting residues, not unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

### Regular approximants

For fixed \(Q\ge1\), use a finite vector \(\boldsymbol\beta\) for which \(1,\beta_1,\ldots,\beta_s\) are linearly independent over \(\mathbb Q(\alpha)\). For each residue \(r\bmod Q\) prescribe a Jordan-measurable set \(U_r\subseteq\mathbb T^s\) (its boundary has Haar measure zero). The regular filter \(P\) consists of \(m\) for which \(\boldsymbol\beta m\bmod1\in U_{m\bmod Q}\), with \(s=0\) allowing ordinary periodic sets. Its density is
\[
 \delta=\frac1Q\sum_r |U_r|.
\]
Indeed, the rotation is equidistributed separately on each progression by [Weyl's criterion](https://zenodo.org/records/2425535). The data \(Q,\boldsymbol\beta,U_r\) may vary with the approximant. Positive upper density in the relevant metric is enough: arbitrarily close approximation by sets with densities implies that the density of \(M\) exists and the approximants' densities approach it.

### Invert the quotient, not the residue modulus

Write \(c_j=j+\alpha\) for \(j\ge1\). The \(j\)-th activated layer consists of \(n=\lfloor c_j m\rfloor\) with \(m\in P\). For a given \(n\) the only possible modulus in this layer is \(m=\lceil n/c_j\rceil\), and it occurs exactly when \(0<m-n/c_j<1/c_j\); the endpoints are impossible by irrationality. Use coordinates
\[
 u_j=\left\{\frac{n}{Q c_j}\right\},\qquad
 \mathbf v_j=\frac{n\boldsymbol\beta}{c_j}\bmod1 .
\]
In \(u_j\) there is one circular interval of length \(1/(Qc_j)\) immediately before each point \(r/Q\), with \(r\) labeling the candidate's residue. On that interval the rotation condition is a translation of \(U_r\) in \(\mathbf v_j\), by the computable correction \(\boldsymbol\beta(m-n/c_j)\). Consequently each layer indicator \(X_j\) has limiting mean \(\delta/c_j\), and its average over \(\mathbf v_j\) is the step function \(f_j(u_j)\) of height \(|U_r|\) on those intervals and zero elsewhere. All finite joint limiting means exist: geometric sums on characters give the Haar law on the orbit closure of the finite vector of frequencies. Each layer boundary is null for its marginal, hence also in any joint law. This also justifies comparing the limiting natural and logarithmically weighted moments of a finite bank.

### Degree at least three: pairwise independence

For \(j\ne k\), \(1,c_j^{-1},c_k^{-1}\) are rationally independent unless \(\alpha\) satisfies a nonzero rational polynomial of degree at most 2: multiply a potential relation by \(c_jc_k\) and evaluate at the two distinct formal poles to rule out the identically zero polynomial. The independent \(\boldsymbol\beta\) add no relations. Thus for \(\alpha\) of degree at least 3, including transcendental \(\alpha\), the two layers are independent. In the transcendental case the same pole argument works for every finite bank, so for that case its exact uncovered density is the product \(\prod_j(1-\delta/c_j)\).

### Quadratic case: sum the surviving resonances

Let \(A\alpha^2+B\alpha+C=0\) be integral with \(A>0\), and \(G_j=A j^2-Bj+C\). For sufficiently large \(j\), \(G_j>0\) and \(G_j\asymp_\alpha j^2\). We have
\[
 \frac{1}{c_j}=\frac{Aj-B-A\alpha}{G_j}.
\]
The additional rotation coordinates of a pair of layers are independently Haar even conditional on the two \(u\)-coordinates. In fact a resonance involving any \(\beta_i\) would require \(h/c_j+\ell/c_k=0\) with rational \(h,\ell\) not both zero, impossible since \(c_j/c_k\) is irrational. Thus the covariance is exactly that of \(f_j,f_k\) on the two base coordinates.

A base resonance \(\ell/(Qc_j)+m/(Qc_k)\in\mathbb Z\) must first cancel its \(\alpha\) coefficient. Put \(h=\gcd(G_j,G_k)\); then \((\ell,m)=t(G_j/h,-G_k/h)\), and the rational part requires \(Qh\mid tA(j-k)\). Hence the nonzero resonances are the nonzero multiples of
\[
 \left(\frac{QG_j}{D_{jk}},-\frac{QG_k}{D_{jk}}\right),\qquad
 D_{jk}=\gcd(A(k-j),Qh).
\]
Each \(f_j\) has total variation at most \(2Q\), so \(|\widehat f_j(\ell)|\le Q/(\pi|\ell|)\) for \(\ell\ne0\). The resonant product is absolutely summable. Computing first with finite Fejér sums and then taking the limit in marginal \(L^2\) therefore gives
\[
 |\operatorname{Cov}(X_j,X_k)|\ll_\alpha
 \frac{D_{jk}^2}{j^2k^2}
 \ll_\alpha \frac{Q^2\gcd(k-j,G_j)^2}{j^2 k^2}.
\]
The last inequality follows by bounding \(\gcd(A(k-j),Qh)\le AQ\,\gcd(k-j,G_j)\) prime by prime. Now expand \(\gcd(k-j,G_j)^2\le\sum_{e\mid G_j,\ e\mid k-j}e^2\). For \(k>j\) the sum of \(k^{-2}\) over \(k=j+te\), \(t\ge1\), is \(O(1/[e(j+e)])\) by comparison with an integral. Thus the inner sum is \(O(\sum_{e\mid G_j}e/(j+e))=O(\tau(G_j))\), and the entire pair tail satisfies
\[
 \sum_{k>j\ge J}|\operatorname{Cov}(X_j,X_k)|
 \ll_\alpha Q^2\sum_{j\ge J}\frac{\tau(G_j)}{j^2}
 \ll_\alpha Q^2 J^{-1/2}.
\]
Here the elementary bound \(\tau(t)\ll t^{1/4}\) follows by bounding the ratio \((a+1)/p^{a/4}\) for the finitely many small primes and using \((a+1)\le p^{a/4}\) for all others. The quadratic covariance need not vanish: for \(\alpha=\sqrt2-1\), \(j=1,2\) have \(2/c_1-1/c_2=1\). With all moduli selected, the second hit is an almost-everywhere subset of the first in the limiting torus law.

### A movable harmonic bank gives density one

Let \(P\) approximate \(M\) with upper symmetric-difference density \(\eta\) in the requested metric and density \(\delta>0\). For any large target expected count \(R\), choose the first layer \(J\) after the activation cutoff, and in the quadratic case large enough that \(Q^2J^{-1/2}\) times the fixed covariance constant is at most 1. Choose \(K\ge J\) minimally with
\[
 R\le\mu:=\delta\sum_{j=J}^K\frac1{c_j}\le R+1.
\]
The harmonic series diverges after every finite start. The limiting hit count on this bank has variance \(\le\mu+2\). Chebyshev bounds the upper uncovered density for \(P\) on this bank by \((\mu+2)/\mu^2\), in either metric.

For each \(j\), the image of \(P\triangle M\) under \(m\mapsto\lfloor c_jm\rfloor\) costs at most \(\eta/c_j\) in upper natural density, by rescaling the horizon. The same holds in upper logarithmic density since \(1/\lfloor c_jm\rfloor=(c_j m)^{-1}+O_{c_j}(m^{-2})\). Thus switching to \(M\) costs at most \(\eta\mu/\delta\) on this finite bank. First choose \(R\) large, then choose the approximant with \(\eta\ll\delta/R\), then move \(J\) as far out as its period requires. This order is essential: the approximation price depends on the harmonic size of the bank, not on its starting layer. Letting the two errors tend to zero proves the claim. For example, one may take \(\alpha\) the root of \(x^3+x-1\) in \((0,1)\), and keep only \(m\equiv2\bmod7\) with \(\{\sqrt2 m\}\in[1/5,2/5]\); here \(\sqrt2\notin\mathbb Q(\alpha)\) by degrees, and \(\delta=1/35\).

**Boundary.** The theorem says density one on the actual positive integers for this class; it does not infer a profinite Haar equality from that fact. Nor does it cover an arbitrary irregular modulus selector, or arbitrary bounded errors in the phase. For example, choosing only even moduli and allowing a separate error of 0 or 1 to force the marked residues odd prevents density one outright.

### Exact replay

Check inverse layer and marked-rotation equivalence for cubic and quadratic examples using rational brackets, and the primitive resonance spacing by literal divisibility for three quadratic equations. This tests identities, not asymptotic convergence.

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const D=10n**18n;
function bracket(f){let u=0n,v=D;while(v-u>1n){const m=(u+v)/2n;if(f(m)<0n)u=m;else v=m;}return [u,v];}
const ceil=(a,b)=>(a+b-1n)/b;
let inverseChecks=0,markedChecks=0,resonanceChecks=0;
for(const [l,h] of [bracket(x=>x*x+2n*x*D-D*D),bracket(x=>x*x*x+x*D*D-D*D*D)]){
 const f=m=>{const a=m*l/D,b=m*h/D;if(a!==b)throw Error("floor bracket");return a;};
 const root2=bracket(x=>(x+D)*(x+D)-2n*D*D);
 function gate(m){const a=(m*root2[0])%D,b=(m*root2[1])%D;if((a*5n/D)!==(b*5n/D))throw Error("rotation bracket");return m%7n===2n&&a*5n/D===1n;}
 for(let j=1n;j<=16n;j++){
  const direct=new Map();
  for(let m=1n;m<=1800n;m++)direct.set(j*m+f(m),gate(m));
  for(let n=1n;n<=1800n;n++){
   const a=ceil(n*D,j*D+h),b=ceil(n*D,j*D+l),c=j*a+f(a)===n;
   if(a!==b||c!==direct.has(n))throw Error("layer");
   inverseChecks++;
   if((c&&gate(a))!==(direct.get(n)===true))throw Error("gate");
   markedChecks++;
  }
 }
}
for(const [A,B,C] of [[1,2,-1],[1,1,-1],[2,0,-1]])for(const Q of [1,2,3,7,19]){
 const G=j=>A*j*j-B*j+C;
 for(let j=3;j<=42;j++)for(let k=j+1;k<=65;k++){
  const a=G(j),b=G(k),h=gcd(a,b),D=gcd(A*(k-j),Q*h),L=Q*a/D,M=Q*b/D;
  if(L*b!==M*a||((A*j-B)*L*b-(A*k-B)*M*a)%(Q*a*b))throw Error("resonance");
  const spacing=Q*h/D;
  for(let t=1;t<=80;t++){
   const l=t*a/h,m=t*b/h;
   if(((((A*j-B)*l*b-(A*k-B)*m*a)%(Q*a*b))===0)!==(t%spacing===0))throw Error("primitive step");
   resonanceChecks++;
  }
  if(D>A*Q*gcd(k-j,a))throw Error("gcd majorant");
 }
}
console.log({inverseChecks,markedChecks,resonanceChecks});
```

Output: `inverseChecks=57600, markedChecks=57600, resonanceChecks=2040000`.
