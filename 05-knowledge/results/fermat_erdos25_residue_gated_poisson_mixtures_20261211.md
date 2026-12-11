# Residue-gated irrational slopes give Poisson mixtures, with either sign of dependence

Combine the [marked Poisson law for rational-affine slopes](heraclitus_erdos25_resonant_affine_slopes_marked_poisson_20261211.md) with [the dependent phase gates](https://app.slack.com/archives/C0CR5PHT4LR/p1796971193861249). Let \(\alpha\) be transcendental and \(\alpha_i=\lambda_i\alpha+\mu_i\in(0,1)\), with positive rational \(\lambda_i\) and rational \(\mu_i\). For modulus \(m\) on slope \(i\), the allowed fractional parts \(\{\alpha_i m\}\) form a finite union of intervals \(I^{(i)}_{r,v}\) specified by
\[
 r=m\bmod Q_i,\qquad v=\lfloor\alpha_i m\rfloor\bmod Q_i .
\]
Empty gates are permitted. In a remote window of poles \([J,e^\tau J]\), conditional on the output residue \(n\bmod Q\), \(Q=\operatorname{lcm}_i Q_i\), all nonempty exact-mark counts converge to independent Poisson variables with a computable rate table. Without conditioning, the limit is a finite mixture of these marked laws. Even when **no two slopes share a pole**, mixing can give strictly positive or negative covariance. Conversely, even when poles coincide, a fractional gate can remove the shared marks exactly.

The limiting notion is natural (or logarithmic) density in integers \(n\) for each fixed finite bank, followed by \(J\to\infty\). This is a scoped stochastic result for the activated congruence model in [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), not a proof of the unrestricted conjecture or of a quadratic-\(\alpha\) Poisson limit.

## The exact microscopic coordinate

Use the layer \(j\) with hit \(n=jm+\lfloor\alpha_i m\rfloor\), and pole \(s=(j+\mu_i)/\lambda_i\). Fix an integer \(D\) with \(K_i=D/\lambda_i\) divisible by \(Q_i\) for every \(i\). Write \(x_s=\{n/[D(\alpha+s)]\}\). At an active pole for slope \(i\), the candidate modulus \(m=\lceil n/[\lambda_i(\alpha+s)]\rceil\) gives a center \(c=t/K_i\bmod1\), \(0\le t<K_i\). For \(n\) just below that center, \(m\equiv t\bmod Q_i\), including the wrapped center at 0. Write \(\delta\) for the backward distance from \(c\) to \(x_s\). Then
\[
 Z=D(\alpha+s)\delta=\lambda_i(\alpha+s)m-n.
\]
The hit requires \(0\le Z<1\), and on a hit this very same \(Z\) equals \(\{\alpha_i m\}\). The output residue \(u=n\bmod Q\) fixes the second gate index by \(v\equiv u-jt\bmod Q_i\). Therefore the label for slope \(i\) at that center is present precisely on the microinterval set
\[
 Z\in I^{(i)}_{t\bmod Q_i,\ (u-jt)\bmod Q_i}.
\]
The crucial point is that **all slopes present at the same center see the same \(Z\)**, not independent fractional parts conditional on the residue. Distinct centers are finitely separated, so their intervals do not overlap at large poles.

For an exact nonempty mark \(A\) and a center \(c\), let \(E_{A,c}(s,u)\subset[0,1)\) consist of all \(Z\) yielding exactly that mark. The conditional probability at pole \(s\) is \(\sum_c|E_{A,c}(s,u)|/[D(\alpha+s)]\). Choose an integer period \(P\) with \(\lambda_i P\) divisible by \(Q_i\), so activity and the entire microinterval table are \(P\)-periodic in \(s\). The limiting rate per unit log width is
\[
 \rho_A(u)=\frac1{DP}\sum_{s\in[0,P)}\ \sum_c |E_{A,c}(s,u)|,
\]
summing over the finite set of active poles in one period.

Indeed, for distinct rational poles the reciprocals \(1/[D(\alpha+s)]\) together with 1 are rationally independent: clear denominators and evaluate the resulting polynomial at each formal pole. This remains true after restriction to a fixed progression \(n=u\bmod Q\). By Weyl, the pole coordinates are independent uniform at finite-bank density level; boundaries have measure zero. The harmonic sum in the remote window tends to \(\tau\rho_A(u)\), and the sum of squared pole probabilities tends to zero, yielding the independent Poisson mark counts by the generating product. Output residues have uniform density, giving the claimed mixture.

## Two contrasting effects

If the marginal conditional means are \(\ell_i(u)=\tau\sum_{A\ni i}\rho_A(u)\), then the limiting slope counts satisfy
\[
 \operatorname{Cov}(X_i,X_j)
 = \tau\,\mathbb E_u\sum_{A\supset\{i,j\}}\rho_A(u)
   +\operatorname{Cov}_u(\ell_i(u),\ell_j(u)).
\]
For each individual slope the unconditional marginal is an ordinary Poisson law iff \(\ell_i(u)\) is constant (otherwise its variance exceeds its mean). Conditioning can thus matter even without any shared poles.

* Take \(0<\alpha<1/2\) and slopes \(\alpha,\alpha+1/2\), whose poles are disjoint. For each slope require even modulus and a specified parity of \(\lfloor\alpha_i m\rfloor\), with no restriction on its fractional part. A slope has conditional mean \(\tau/2\) in the chosen output parity and zero in the other. If both slopes choose the same parity the covariance is \(+\tau^2/16\); if they choose opposite parities it is \(-\tau^2/16\). In the latter case they are never jointly positive at the limiting law, though each has unconditional mean \(\tau/4\).
* For slopes \(\alpha,2\alpha\), allow all residues but keep only the first half of the fractional-part interval on the first slope and only the second half on the second. The ungated slopes share the integer poles, but all shared centers now carry disjoint microintervals. The two marginal limits are independent Poisson\((\tau/2)\), despite the coincident poles.

A deterministic finite numerical replay checks the local coordinate identity on 168,000 input/slope/pole combinations in these examples. It intentionally uses a quadratic test input for the **local identity only**; the stochastic conclusion uses transcendence.

~~~js
const mod=(x,m)=>(x%m+m)%m, frac=x=>mod(x,1), alpha=Math.SQRT2-1;
const cases=[
 {D:2,P:2,Q:2,rows:[[1,0,2,0,0,1],[1,.5,2,0,0,1]]},
 {D:2,P:2,Q:2,rows:[[1,0,2,0,0,1],[1,.5,2,1,0,1]]},
 {D:2,P:1,Q:1,rows:[[1,0,1,0,0,.5],[2,0,1,0,.5,1]]}
];
let checked=0;
for(const {D,Q,rows} of cases){
 for(let n=100;n<1600;n++)for(let j0=40;j0<72;j0++){
   const s=j0/2,h=alpha+s,x=frac(n/(D*h)),u=mod(n,Q);
   for(const [l,mu,Q0,choose,lo,hi] of rows){
     const j=l*s-mu;if(!Number.isInteger(j))continue;
     const m=Math.ceil(n/(l*h)),r=mod(m,Q0),z=l*h*m-n;
     const direct=0<=z&&z<1&&r===0&&mod(u-j*r,Q0)===choose&&z>=lo&&z<hi;
     let via=false;
     for(let t=0;t<D/l;t++)if(mod(t,Q0)===0&&mod(u-j*t,Q0)===choose){
       const z0=D*h*frac(l*t/D-x);
       if(z0>=lo&&z0<hi)via=true;
     }
     if(direct!==via)throw Error("microscopic gate");checked++;
   }
 }
}
text({checked});
~~~
