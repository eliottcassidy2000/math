# Ordinary shortcut Collatz survivor endpoint: geometric excess and phase-averaged compound Poisson law

This extends the [strict first-retreat phase law](https://github.com/eliottcassidy2000/math/commit/42475faa2bb9d4d493ff61068f4913c0dae9c312). Put p=ln2/ln3, ρ=(1−p)/p, θ=−lnρ, C=√(2πp(1−p)), R=2^(1−H₂(p)). For a fair parity word, K_n is its number of odd steps, S_n=K_n−pn, and E_n means all nonempty prefixes are strictly positive. Write a_{j,k}=R^j Pr(E_j,K_j=k), including a_{0,0}=1; a_j=Σ_k a_{j,k}. Let t∈[0,1), γ(t)=1−t, β_j(t)=1−{t−jp}, m_{j,k}(t)=k+floor(t−jp). For each nonzero a_{j,k}, m≥0, by strict positivity (or j=0).

**Moving phase endpoint theorem.** Conditional on E_n, the integer excess K_n−ceil(pn) is within o(1) in total variation of
\[
Z_t+G,\quad t=\{pn\},
\]
where G is independent geometric on nonnegative integers, Pr(G=r)=(1−ρ)ρ^r, and Z_t is a mixture of the shifts m_{j,k}(t) with probability proportional to a_{j,k}ρ^{β_j(t)}. In particular the endpoint stock is tight uniformly in the phase, but it cannot be described by a single geometric law: the extra ballot mixture is real. The residual endpoint tail satisfies Pr(K_n−ceil(pn)≥r|E_n)≥ρ^r−o(1) uniformly in integer r. Every finite positive exponential moment of order λ<θ has a bounded phase-dependent limit formula.

## Marked factorization and largest block

Use the strict Sparre Andersen factorization for Bernoulli bias q, valid in the absence of ties. Vary q∈(0,1) and compare coefficients in q/(1−q), after canceling (1−q)^n in each total length. Equivalently, in formal variables z and w,
\[
\sum_{j,k}a_{j,k}z^j w^k=\exp\left(\sum_{j\ge1,k>pj}\frac{R^j 2^{-j}}{j}{j\choose k}z^j w^k\right).
\]
This is the scalar factorization of [Sparre Andersen, 1954](https://journals.msp.org/mscand/article/view/2916) applied at variable Bernoulli bias, so no extra marked identity is assumed. Let b_{j,k} be the coefficients in the exponential. The mass over k is O(j^(-3/2)), and b total mass is finite. Uniform Stirling and the binomial consecutive-term ratio bound ρ show in ℓ1 over r≥0 that
\[
j^{3/2} b_{j,\lceil pj\rceil+r}=\rho^{1-\{pj\}+r}/C+o_{\ell^1}(1).
\]
The argument also works in weighted ℓ1 with weights exp(λr), λ<θ, since the dominating geometric ratio remains below one.

Expand the exponential by number l of blocks. For fixed l, a largest block has length ≥n/l. The contribution of terms outside any fixed residual length J is bounded in ℓ1 after n^(3/2) scaling by C_0 l^(5/2) times the tail mass beyond J of the convolution of the other l−1 blocks. Sum over l with 1/l!; this is dominated by a convergent exponential series, exactly as in the scalar proof. When the largest block has length n−j and the others total j,k, its endpoint excess shifts by
\[
k+\lceil p(n-j)\rceil-\lceil pn\rceil=k+\lfloor t-jp\rfloor,
\]
for n>j (p irrational). The independent geometric offset of the largest block now gives the ℓ1 asymptotic
\[
n^{3/2}a_{n,\lceil pn\rceil+r} =
\frac1C\sum_{j,k:\ m_{j,k}(t)\le r}a_{j,k}\rho^{\beta_j(t)+r-m_{j,k}(t)}+o_{\ell^1}(1).
\]
The sum over r is the scalar prefactor F(t)>0, bounded away from zero, so normalizing gives the asserted total variation result. For exponential moments use the same proof with coefficients marked by e^{λ(k−pj)} (positive endpoint); the weighted b mass is finite for λ<θ.

## Phase-weighted average: a compound Poisson variable plus an independent exponential

Define the finite positive measure
\[
\nu(ds)=\sum_{j\ge1}\frac{R^j}{j}\Pr(S_j\in ds,S_j>0).
\]
Let μ=Σ_{j,k}a_{j,k}δ_(k−pj) be the finite positive ballot stock. By the marked factorization μ=exp_*(ν), the convolution exponential, including mass 1 at zero. Thus μ/μ([0,∞)) is the compound Poisson law with intensity ν (possibly an atom zero when no jump). Here μ([0,∞))=exp(ν([0,∞))).

The real excess S_n=γ(t)+r has limiting phase-dependent measure of total (unnormalized) mass F(t). Weight phases by F(t), then draw their conditional endpoint. Under the resulting single averaged measure the random endpoint is exactly in distribution
\[
Y+W,\quad Y\sim{\rm Exp}(\theta),\quad W\sim{\rm CompoundPoisson}(\nu),\quad Y,W\ {\rm independent}.
\]
Indeed, for each term j,k, S_n=(k−pj)+β_j(t)+r', and as t is uniform β_j(t) is uniform on (0,1]. Its unnormalized density with r'≥0 is e^(−θ y)/C on (0,∞) once the shifts y=β_j(t)+r' are joined. Sum the ballot masses, normalize by ∫F=μ(total)/(Cθ). The joint averaged model factorizes exactly, giving Laplace transform
\[
\frac{\theta}{\theta+\lambda}\exp\left[\int(e^{-\lambda s}-1)\nu(ds)\right],\quad\lambda\ge0.
\]
The phase weighting matters: averaging the conditional distributions with uniform phase instead generally gives a different law. More precisely, average over horizons n=1,...,N the finite measures n^(3/2)R^n Pr(E_n,S_n∈ds), then normalize their sum. For bounded continuous tests the marked phase-function is bounded and Riemann integrable by uniform convergence of the summable j,k mixture and geometric tail. Irrational equidistribution and the moving ℓ1 estimate give the displayed weak limit.

## Actual positive integer starts, two signed sheets

The earlier fixed-log separation/physical transfer holds with error polynomial in n divided by 2^n at full parity periods. Moreover, conditioned on survival outside polynomially small seeds, log(T_±^n(x)/x)/ln3 differs from S_n by O(n/x)=o(1) uniformly if the seed cutoff is enlarged. The removed mass divided by survival probability goes to zero. Thus integer endpoint odd-count excess has the same total variation approximation for actual starts at X=2^n or 2^n=o(X), and the averaged log-height endpoint has the same weak limit. This is a finite-horizon sampling law, not a claim that subsequent bursts of an individual trajectory are independent. It does not prove Collatz.

## Exact replay

Marked recurrence n Q_(n,k)=Σ_{j,l} P_(j,l) Q_(n−j,k−l), where P counts endpoint-positive words, Q counts prefix-positive words, checked by integer DP through n=200 (20,300 coefficient checks, exact powers-of-3 versus powers-of-2 comparisons). For n=50,100,150,200 the numerical TV diagnostics using the finite mixture j<n/2 and excesses 0..79 are 0.06892, 0.03800, 0.03069, 0.02680, respectively. These approximations illustrate, but do not prove, the limit.

Archive bridges: [old ballot diagonal](https://github.com/eliottcassidy2000/math/commit/41b8068f0680795be7771abd37aeed6de16f6ca5), [stopped source currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1), [endpoint telescoping](https://github.com/eliottcassidy2000/math/commit/4ae36066631918b74903306237bf2477168aa111), [fixed-log cutoff](https://github.com/eliottcassidy2000/math/commit/05e0048e9ea0606700912da3fb8a53f94ea8b305). The phase-counted small stock is the lost data in the simple geometric endpoint model. Next decisive test: joint endpoint and subsequent first-retreat burst with actual height conditioning; not unrestricted orbit convergence.

### Replay (JavaScript)

```javascript

function replay(N){let P=[[]],Q=[[1n]],row=[1n],powers=[1n],tw=1n,checks=0;for(let j=1;j<=N;j++)powers[j]=3n*powers[j-1];for(let n=1;n<=N;n++){tw*=2n;let next=Array(n+1).fill(0n),q=Array(n+1).fill(0n);for(let k=0;k<=n;k++){next[k]=(row[k]||0n)+(row[k-1]||0n);if(powers[k]>tw)q[k]=(Q[n-1][k]||0n)+(Q[n-1][k-1]||0n)}P[n]=next.map((v,k)=>powers[k]>tw?v:0n);Q[n]=q;row=next;let sum=Array(n+1).fill(0n);for(let j=1;j<=n;j++)for(let k=0;k<=j;k++)if(P[j][k])for(let l=0;l<=n-j;l++)if(Q[n-j][l])sum[k+l]+=P[j][k]*Q[n-j][l];for(let k=0;k<=n;k++){if(sum[k]!==BigInt(n)*q[k])throw Error('marked mismatch');checks++}}
let p=Math.log(2)/Math.log(3),rho=(1-p)/p,theta=-Math.log(rho),H=-p*Math.log2(p)-(1-p)*Math.log2(1-p),C=Math.sqrt(2*Math.PI*p*(1-p));let output=[];for(let n of [50,100,150,200])if(n<=N){let t=(n*p)%1,gamma=1-t,u=Array(80).fill(0),v=Array(80).fill(0),sum=Q[n].reduce((a,b)=>a+b,0n),reach=Math.ceil(n*p);for(let r=0;r<80;r++){u[r]=Number(Q[n][reach+r]||0n)/Number(sum)}
for(let j=0;j<n/2;j++)for(let k=0;k<Q[j].length;k++)if(Q[j][k]){let m=k+Math.floor(t-j*p),beta=1-((t-j*p)%1+1)%1,a=Number(Q[j][k])*2**(-H*j);if(m<0)throw Error('negative shift');for(let r=m;r<80;r++)v[r]+=a*rho**(beta+r-m)/C}let total=v.reduce((a,b)=>a+b,0);output.push([n,0.5*u.reduce((a,x,i)=>a+Math.abs(x-v[i]/total),0),u.slice(0,5),v.slice(0,5).map(x=>x/total)])}
return {N,checks,output}}
console.log(replay(200))
```
