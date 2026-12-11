# Erdős #25: rare activated unions whose fractional dividing-cover cost is one

**PROVED.** For every \(\epsilon>0\) there is a squarefree divisibility antichain of distinct activated singleton moduli with natural hit density in \((0,\epsilon)\), for every allowed choice of fine residues. Yet every tail has fractional dividing-cover cost exactly one, even if arbitrary arities and unsafe (enlarging) divisor faces are allowed. This remains true after deleting any subfamily of finite reciprocal mass. The unrestricted [Erdős #25](https://www.erdosproblems.com/25) is not resolved.

A fractional dividing cover assigns nonnegative weights \(w_F\) to residue cylinders \(F=[b]_d\); each rule \([r]_m\) must receive weight at least one from faces containing it with \(d\mid m\). The cost is \(\sum_F w_F/d_F\). The modulus-one face is allowed, with cost \(w_0\); excluding it will make the example's minimum infinite. Positivity matters: a signed inclusion–exclusion count is not such a cover.

## 1. The exact asymptotic loss on one prime bank

For a finite prime bank \(B\), put \(b_p=1/p\), \(b_S=\prod_{p\in S}b_p\), \(\lambda=\sum_{p\in B}b_p\), and \(e_t=\sum_{|S|=t}b_S\). Require \(j\) zero marks, so the minimal cylinders \(C_S\) are indexed by the \(j\)-subsets. Write \(\mu_B\) for the Haar mass of the bank event \(\{N_B\ge j\}\), and \(C_B\) for the fractional covering cost of all its \(j\)-subsets by divisor faces, including the empty face.

At any one level \(k\), giving every \(k\)-face weight \(1/\binom jk\) is feasible. In the other direction put \(D=\max_{0\le t\le j}e_t\). Assign each \(j\)-subset the dual weight \(b_S/D\). The total assigned weight above any \(T\) is \(b_T e_{j-|T|}(B\setminus T)/D\le b_T\), so summing the cover inequalities against these weights gives
\[
 \frac{e_j}{D}\le C_B\le\min_{0\le k\le j}\frac{e_k}{\binom jk}.
\]
This uses the same coverage functional as a [fractional expectation threshold](https://sites.math.rutgers.edu/~narayanan/pdf/frac_thresh.pdf), here at fixed, heterogeneous probabilities. For equal probabilities the upper bound is exact by averaging over all permutations; for prime probabilities neither symmetry nor an arity cap is assumed.

Take \(\lambda=\alpha j+o(1)\) for a fixed \(0<\alpha<1\), with \(\max b_p\le j^{-3}\). Uniformly for \(t\le j\),
\[
 e_t=(1+o(1))\lambda^t/t!.
\]
In the ordered expansion of \(\lambda^t\), the proportion with a repeated index is at most \(\binom t2\sum b_p^2/\lambda^2\le\binom t2\max b_p/\lambda=o(1)\). If \(\ell=\lfloor\lambda\rfloor\), the Poisson mass \(\lambda^t/t!\) is maximal at \(\ell\) (and possibly at \(\ell-1\)). Choose \(k=j-\ell\) in the primal bound. The two resulting bounds agree up to \(1+o(1)\):
\[
 C_B\sim\frac{\lambda^j/j!}{\lambda^\ell/\ell!}.
\]
The Haar bank mass is
\[
 \mu_B\sim \frac{e^{-\lambda}\lambda^j}{(1-\alpha) j!}.
\]
Indeed the probability of exactly \(t\) marks is \(\prod(1-b_p)e_t(b_p/(1-b_p))\). This gives the Poisson relative asymptotic at \(t=j+i\) for each fixed \(i\). The ratio of consecutive probabilities after level \(j\) is at most \(\sum b_p/(1-b_p)/(t+1)\), by ordering the added mark, and is bounded by a fixed constant less than one for large \(j\). Sum the ratios by dominated convergence. Stirling now gives
\[
 \frac{C_B}{\mu_B}\sim(1-\alpha)\sqrt{2\pi\lambda}.
\]
This is a square-root loss against the actual tail probability even for the best positive fractional cover, not a loss in choosing the moment order.

## 2. Replicate the gap, then delay activation until the coarse period

Use \(\alpha=1/2\) and set \(u_j=2e^{-j/2}(j/2)^j/j!\). For each sufficiently large \(j\) take \(K_j=\lfloor \eta j^{-3/2}/u_j\rfloor\) disjoint banks, each with load in \([j/2,j/2+j^{-3}]\) and \(\max b_p\le j^{-3}\). This is possible greedily in one alternating list of consecutive primes, whose reciprocal sum diverges. The estimates above are uniform over the banks: \(K_j u_j\sim\eta j^{-3/2}\) since \(u_j\) decreases exponentially. The sum of all \(\mu_B\) therefore converges, whereas the sum of all \(C_B\) diverges by comparison with \(\sum_j 1/j\). Choose \(\eta>0\) small and the starting \(j\) large enough so the sum of Haar masses is \(<\epsilon\).

For every minimal zero tag \(C_S\) in every bank \(B\), lift it repeatedly using the [private-prime moment construction](erdos25_open_gate_realization_no_moving_rank_erdos_20261211.md#2-a-same-scale-bank-has-a-uniform-positive-hit-probability), with fresh primes from the other alternating list. The bank success bound is uniform in arbitrary fine residues. Use enough independent private sub-banks per visit to give conditional success at least \(1/2\); independent revisits make the fine-rule limsup over \(S\) fill \(C_S\) a.e. Keep only its zero coarse marks fixed. Within a private bank use equal-sized subproducts of at least two private primes; different banks use disjoint private primes. This yields distinct squarefree incomparable moduli. Demand also that every fine modulus over \(B\) is at least \(Q_B=\prod_{p\in B}p\), which can be done by starting its private bank sufficiently far out.

Let \(U=\bigcup_B\{N_B\ge j(B)\}\). It is the Haar union of the fine rules up to null sets. If the activated rules over \(B\) hit by \(X\), then \(X\ge Q_B\). The coarse event is \(Q_B\)-periodic, so at most \(\mu_B(X+Q_B)\le2\mu_B X\) of the first \(X\) integers satisfy it. The summable bank masses now give a vanishing upper natural tail from late banks. The finite union of earlier coarse banks is periodic, and finite subcollections of full fine rules give the matching lower natural density by continuity from below. Thus the hit density is \(\mu(U)\in(0,\epsilon)\). This **startup guard** is essential to this proof: one cannot sum the optimal fractional costs in this construction. Deleting rules of finite reciprocal mass, including any finite prefix, removes a Haar-null limsup by Borel–Cantelli; each \(C_S\) is still filled and the density proof survives.

## 3. The global cost cannot drop below the trivial cover

Fix any such deletion. Suppose a fractional dividing cover of the retained fine rules has finite cost. Every nontrivial face used by the cover belongs to a unique coarse bank \(B\): its nonempty prime support is drawn from that bank and the private primes assigned to it, disjoint from all other banks and their private primes. Discard unused faces. Write \(R\subset B\) for a face's bank support, and \(d'\) for its private divisor. The bank residue is zero on \(R\), and the face's cost is \(w_F b_R/d'\).

Fix a minimal tag \(C_S\) and a Haar-generic point in it, which matches some retained fine rule over \(S\). The faces covering that rule use bank supports \(R\subseteq S\). Therefore the sum of the weights of *all* such bank-compatible faces whose **private** labels match the point, plus the global modulus-one weight \(w_0\), is at least one. Average conditional on \(C_S\). Every private phase has unchanged probability \(1/d'\), so these inequalities give a fractional cover of the bank's \(j\)-subsets at level \(1-w_0\), with weight \(\sum_{F:\,\mathrm{support}_B(F)=R}w_F/d'\) on \(R\). Purely private faces simply become empty faces of this bank. The induced cost is exactly the original nontrivial-face cost charged to \(B\).

If \(w_0<1\), summing over the banks forces cost at least \((1-w_0)\sum_B C_B=\infty\), a contradiction. Thus every finite-cost cover has \(w_0\ge1\); the sole modulus-one face gives equality. No assumption that an individual divisor tag is safe was used.

This is beyond a fixed-arity obstruction: the [fractional tail criterion with bounded compatible-gcd certificate](https://github.com/eliottcassidy2000/math/commit/115de613d181ef4e53fb699f9c3c17a2d94caee1) is consistent with it because that hypothesis is not present. The [rare-bank hybrid obstruction](erdos25_low_density_hybrid_prime_score_obstruction_erdos_20261211.md) used a summable factorial charge to prove its integer bound; in the replicated family **all** such positive fractional charges fail. The arithmetic density proof instead keeps full bank periods and the exact late activation information. The result does not exclude nondividing, arbitrary horizon-dependent, or signed methods.

## Replay

The script checks 2,220 dual capacities and 126 primal/dual comparisons with exact CRT weights in four small banks, and four numerical checks of the Poisson loss. Infinite density and divergence use the proof rather than these checks.

```js
const ck=x=>{if(!x)throw Error("check");};
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const bin=(n,k)=>{let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a;};
let capacities=0,comparisons=0;
for(const P of [[2,3,5,7,11],[13,17,19,23,29,31],[41,43,47,53,59,61,67],[71,73,79,83,89,97,101,103]]){
 const m=1<<P.length, prod=Array(m).fill(1n);for(let s=1;s<m;s++){const i=31-Math.clz32(s&-s);prod[s]=prod[s&(s-1)]*BigInt(P[i]);}
 const Q=prod[m-1],w=prod.map(q=>Q/q),e=Array(P.length+1).fill(0n);
 for(let s=0;s<m;s++)e[pc(s)]+=w[s];
 for(let j=1;j<=P.length;j++){
  const max=e.slice(0,j+1).reduce((a,b)=>a>b?a:b);
  for(let t=0;t<m;t++)if(pc(t)<=j){
   let cap=0n;for(let s=0;s<m;s++)if((s&t)===t&&pc(s)===j)cap+=w[s];
   ck(Q*cap<=max*w[t]);capacities++;
  }
  for(let k=0;k<=j;k++){ck(e[j]*bin(j,k)<=max*e[k]);comparisons++;}
 }
}
const lf=n=>{let s=0;for(let k=1;k<=n;k++)s+=Math.log(k);return s;};
for(const j of [100,500,1000,5000]){
 const a=.5,l=a*j,k=Math.floor(l);
 let term=1,tot=1;for(let i=1;i<=80;i++){term*=l/(j+i);tot+=term;}
 const rat=Math.exp(l-k*Math.log(l)+lf(k))/tot;
 ck(Math.abs(rat/((1-a)*Math.sqrt(2*Math.PI*l))-1)<.04);
}
console.log({capacities,comparisons,poissonDiagnostics:4});
```
