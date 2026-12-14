# Many ordered marks expose a residue obstruction to Frobenius stability

Three ordered marks trivialize projective chart descent. Keeping **almost all** available rational marks then changes the dense fixed-class asymptotic: the selected singleton cycles may no longer supply a fair residue. The correction is a finite binomial residue probability, and it can be exactly zero. This extends the [two-mark ratio and quadratic density calculation](https://github.com/eliottcassidy2000/math/blob/a4ed41b3d80a0875227690c7daa0daf1478ef0f0/research/projective_quadratic_frobenius_fixed_density_prefactor_and_five_sets_20261214.md) and the [unmarked all-degree density formula](https://github.com/eliottcassidy2000/math/blob/2454c45180e395bafb81914c82e3247cc2fb3d79/research/weil_projective_frobenius_fixed_classes_sharp_off_centre_20261214.md#addendum-every-fixed-extension-degree-both-characteristics).

## Exact marked count in every field and extension degree

Let \(D\ge2\), \(n=q^D+1\), \(S=q+1\), and \(a_d\) the number of length-\(d\) cycles of \(x\mapsto x^q\) on the projective line, for \(d\mid D\). Thus \(a_1=S\) and \(d a_d=\sum_{e\mid d}\mu(d/e)(q^e+1)\). A size-\(s\) bank carries \(r\ge3\) ordered distinct marked members, and \(r\le s\). Normalize the first three marks to \(0,1,\infty\). The chart is unique and Frobenius fixes the normalized triple, so a fixed marked class is literally a Frobenius-stable normalized bank with each mark rational. For \(r>S\) there are no such classes. For \(3\le r\le S\) their number is exactly
\[
(S-3)_{\underline{r-3}}\,[z^{s-r}]\prod_{d\mid D}(1+z^d)^{a_d-r\mathbf1_{d=1}},
\]
and the total number of marked classes is \((n-3)_{\underline{r-3}}\binom{n-r}{s-r}\). No twisted coset is needed for this count: three fixed labeled points force the normalized return itself. Thus an unmarked fixed class without a fixed chart cannot admit any of these fixed ordered markings.

In particular, if all \(S\) rational marks are used and \(D\) is a prime power with prime divisor \(\ell\), then \(s-S\) must be divisible by \(\ell\). More generally the same count retains the exact attainable sizes through its coefficient, including small-size gaps. If \(D\) is prime, the remaining cycles all have length \(D\) and the only size condition is divisibility by \(D\) within the available range. For quadratic Frobenius over \(\mathbf F_{16}\), five marks give no fixed class at any even bank size, while the unmarked census certainly has fixed even classes.

## Sharp dense asymptotic, including saturation

Fix \(D\), let \(q\to\infty\), and keep \(\alpha=s/n\) in a compact subinterval of \((0,1)\). Uniformly allow arbitrary \(3\le r\le S\). Put \(v=\alpha(1-\alpha)\), \(H(\alpha)=-\alpha\log\alpha-(1-\alpha)\log(1-\alpha)\), \(z_0=(\alpha/(1-\alpha))^{1/D}\), and \(\beta_d=z_0^d/(1+z_0^d)\). Write
\[
g=\gcd\bigl(\{D\}\cup\{d:1<d<D,\ d\mid D\}\bigr),\qquad
\rho=g\Pr\bigl(\operatorname{Bin}(S-r,\beta_1)\equiv s-r\bmod g\bigr)
\]
and
\[
B_r=r(1-\alpha)+\sum_{\substack{d\mid D\\d<D}}d(a_d-r\mathbf1_{d=1})(\beta_d-\alpha).
\]
If \(\rho=0\), the exact count is zero. Otherwise the fraction of fixed marked classes is, relatively and uniformly, \(1+o(1)\) times
\[
\frac{(n)_{\underline3}}{\sqrt D\,(S)_{\underline3}}\,
\frac{(S)_{\underline r}}{(s)_{\underline r}}\beta_1^r\,
e^{-(1-1/D)nH(\alpha)}
\prod_{\substack{d\mid D\\d<D}}\left(\frac{1+z_0^d}{(1+z_0^D)^{d/D}}\right)^{a_d}
\exp\!\left(-\frac{B_r^2}{2Dnv}\right)\rho .
\]

The exact coefficient becomes the tilted evaluation times \(\Pr(X+DY=s-r)\), with \(Y\sim\operatorname{Bin}(a_D,\alpha)\) and independent short-cycle charge \(X=\sum_{d<D}d\,\operatorname{Bin}(a_d-r\mathbf1_{d=1},\beta_d)\). Its mean puts the required \(Y\) at displacement \(-B_r/D\) from its mean. Uniformly in \(r\), \(\operatorname{Var}X=O_D(\sqrt n)\) and \(B_r=O_D(\sqrt n)\). Ignoring an \(o(1)\)-probability tail, the fluctuation of \(X\) is \(o(\sqrt n)\); the binomial maximum-mass bound controls that tail even on the \(n^{-1/2}\) local scale.

Each proper nontrivial divisor contributes a binomial with \(a_d\to\infty\). By finite Fourier inversion on residues modulo \(D\), their sum is asymptotically uniform on the subgroup of multiples of \(g\): a character not annihilating that subgroup has an exponentially decaying coefficient from at least one such divisor. If there are no such divisors the empty sum is exactly uniform on the trivial subgroup. Hence the matching-residue probability is \(\rho/D+o(1)\), or exactly zero when the singleton count cannot match modulo \(g\). Whenever \(\rho>0\), it is bounded away from zero uniformly in \(r\), by compactness for bounded \(S-r\) and convergence to uniform residues for \(S-r\to\infty\). Stirling at distance \(O(\sqrt n)\) for the required \(Y\) now gives \(\rho/\sqrt{2\pi Dnv}\) times the Gaussian factor in the formula. The coefficient-to-value conversion removes \(r\) singleton factors, multiplying by \((z_0/(1+z_0))^r=\beta_1^r\). Dividing by the exact total count above and using Stirling on \(\binom ns\) proves the result.

**What remains at the very last mark.** For quadratic extensions \(g=2\) and \(\rho=1+(-1)^{s-r}(1-2\beta_1)^{S-r}\). When \(S-r\to\infty\) it tends to one. With all singleton sites marked, it is exactly **0 or 2** according to the remaining parity. The displacement \(B_r=S(\beta_1-\alpha)+r(1-\beta_1)\) also changes at order \(\sqrt n\) when \(r\) is proportional to \(q\). For \(D>2\), removing at most \(q+1\) marks does not itself move the Gaussian at that scale, yet the residue factor can still jump. Here \(g=1\) for extension degree with at least two distinct prime factors and equals the unique prime divisor for prime-power degree. Thus the arithmetic saturation effect and the Gaussian displacement have different boundaries.

**Archive braid.** [Rooted cycle observations](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md) ties the budget to what has actually been marked, not the unmarked orbit. [Residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) warns not to average away a congruence after exhausting the free sites. [Height-volume envelopes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/README.md) separate the tilted conditional mass from total entropy. All comparisons are finite and framed.

The replay computes actual Frobenius cycles for three binary extensions and checks the quadratic local formula at several dense sizes and mark counts, including exact zeros at saturation.

```js
console.log((() => {
function cycles(d,poly){
 const Q=1<<d,N=Q+1;
 const F=x=>{if(x===Q)return Q;let r=0;for(let j=0;j<d;j++)if(x>>j&1)r^=1<<(2*j);for(let j=2*d-2;j>=d;j--)if(r>>j&1)r^=poly<<(j-d);return r;};
 let seen=new Set(),a=[];for(let x=0;x<N;x++)if(!seen.has(x)){let y=x,l=0;do{seen.add(y);y=F(y);l++;if(l>d)throw Error("field");}while(y!==x);a.push(l);}
 return a;
}
const profiles=[];
for(const [d,p] of [[2,7],[4,19],[6,67]]){
 const a=cycles(d,p),rem=a.filter(l=>l!==1), sums=new Set([0]);
 for(const l of rem)for(const s of [...sums])sums.add(s+l);
 profiles.push([d,a.sort((x,y)=>x-y).join(","),[...sums].filter(x=>x<=12).sort((x,y)=>x-y)]);
}
function compare(q,a,r){
 const n=q*q+1,S=q+1,T=(q*q-q)/2,s=Math.round(a*n),p=s/n,z=Math.sqrt(p/(1-p)),b=z/(1+z),u=S-r;
 const f=[0];for(let i=1;i<=n;i++)f[i]=f[i-1]+Math.log(i);
 const C=(a,b)=>b<0||b>a||b%1?-Infinity:f[a]-f[b]-f[a-b];
 const logs=[];for(let j=0;j<=u;j++)logs.push(C(u,j)+C(T,(s-r-j)/2));
 const m=Math.max(...logs), rho=1+((s-r)%2?-1:1)*(1-2*b)**u;
 if(m===-Infinity){if(rho!==0)throw Error("bad parity");return "zero";}
 const exact=m+Math.log(logs.reduce((a,b)=>a+Math.exp(b-m),0))-(u*Math.log1p(z)+T*Math.log1p(z*z)-(s-r)*Math.log(z));
 const D=S*(b-p)+r*(1-b), want=Math.log(rho)-Math.log(4*Math.PI*n*p*(1-p))/2-D*D/(4*n*p*(1-p));
 return +(exact-want).toFixed(6);
}
return {profiles,gaussian:[16,32,64,128,256].map(q=>[q,...[.31,.49,.69].flatMap(a=>[3,q-1,q,q+1].map(r=>compare(q,a,r)))])};
})());
```
