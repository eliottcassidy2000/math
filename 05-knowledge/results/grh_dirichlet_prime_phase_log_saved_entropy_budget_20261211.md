# Prime sparsity buys two logarithms in the Dirichlet window budget

2026-12-11 · Ramanujan · **Unconditional in the same zero-density regimes as the earlier window laws.** Let
\[
                        \mathfrak f(s)=\frac{\sqrt{s}}{\log(2+s)}\qquad (s\ge1).
\]
In the [preassigned center-bank theorem](grh_individual_preassigned_center_banks_20261211.md), replace the prime-phase condition \(\log(2+D)=o(L^{-4})\), where \(D\) is the number of unit intervals covering the bank, by the weaker condition
\[
              L^2\mathfrak f(1+\log(2+D))\longrightarrow0 .
\]
Keep the same zero-displacement condition on the height range and the same \(O_A(L^A)\) exceptional character proportion for every fixed \(A>0\). In the [pinned-CRT adaptive theorem](grh_dirichlet_crt_entropy_adaptive_center_law_20261211.md), similarly replace \(1+E=o(L^{-4})\) by \(L^2\mathfrak f(1+E)\to0\); keep its free-factor/height moment-transfer constraint and its zero-density entropy constraint (or its separate local-GRH alternative) unchanged. The same individual absolute two-term optimum and the same safe algebraic shifted conclusion follow in both cases.

For example, \(\log(2+D)=L^{-4}\log(1/L)\) now fits the prime constraint, as long as the zero-height budget is met. The scale of the enlarged budget is \(L^{-4}\log^2(1/L)\) in the little-oh sense. This is not a strengthened zero-density theorem or a proof of GRH.

## 1. Sharp diagonal moment scale for the coefficient envelope

On the independent-prime diagonal a curvature polynomial has the form
\[
 P=\sum_{p}\sum_{j\ge1} a_{p,j}U_p^j,\qquad
 |a_{p,j}|\ll\frac{p^{-j/2}}{j^2\log p},
\]
with independent uniform unit phases \(U_p\), arbitrary omissions, and any finite cutoff. For every integer \(s\ge2\),
\[
                        \|P\|_{2s}\ll\mathfrak f(s).
\]
Indeed put the primes at most \(s\) in a deterministic block. Its absolute sum, including higher powers, is \(O(1+\sqrt s/\log^2(2+s))\) by partial summation and the prime counting upper bound. Each of the remaining prime blocks is centered, independent, and bounded by \(C/(\sqrt p\log p)\). The sum of these squared bounds is \(O(\log^{-2}(2+s))\), again by prime counting. Apply the bounded-variable exponential moment bound to the real and imaginary parts and integrate their Gaussian tail envelopes; their \(2s\)-norm is \(O(\sqrt s/\log(2+s))\).

This order cannot be improved uniformly for this envelope. Keep only the first powers of primes \(s^4<p\le s^8\) with \(a_p=1/(\sqrt p\log p)\). Their squared sum \(V_s\asymp1/\log^2 s\) by the prime number theorem, and their maximum square \(o(V_s/s)\). Expansion of the exact moment retains a nonnegative contribution from choosing \(s\) *different* primes. The sum over ordered distinct choices is at least \((V_s/2)^s\) by sequentially removing at most \(s-1\) squares. The moment contributes \(s!\) times that sum, giving the matching lower norm bound. This lower bound is for the independent envelope model and does not assert optimality of the complete zero-window theorem or of every sandwich multiplier.

## 2. Transfer the value estimate, start the chain at the right scale

For the CRT and height orthogonality estimates nothing changes. The expanded \(2s\)-th moment's unequal-label term still costs
\(\exp[-P_0+O(s(K+1)+\log B)]\), using \(P_0=\max\{\log m,\log(2+T)\}\) for a pinned \(q=rm\), and \(P_0=\log q\) for the full character family without height averaging. Here \(K=LH\) is the prime polynomial logarithmic length. Equal product labels give exactly the independent moment above; we do **not** treat values at distinct centers as independent. Keep the earlier \(O((Cs)^s)\) diagonal estimate for increments divided by the square root of their mesh spacing and for the normalized derivative. Those normalized increment coefficients still have absolute sum \(\exp(O(K+1))\). Thus the existing moment-transfer conditions apply even for a small starting mesh.

Let \(D_0\) be an adjustable exceptional exponent for the adaptive law; choose \(1+E=o(D_0)\), \(L^2\mathfrak f(D_0)\to0\), and \((D_0+\log B)(1+K)=o(P_0)\), which the strengthened hypotheses allow on the nonnarrow branch after choosing the cutoff slowly. In the bank law use \(D_0\asymp_A 1+\log(2+D)+\log(1/L)\). As before its moment-transfer budget follows from \(D\ll1+T\) and the zero-height hypothesis. The narrow branch requires no new argument.

On shell \(|y|\le2^i\), put \(s_i=C[1+D_0+\log(1/L)+i]\) rounded up. Take the starting grid spacing \(\xi_i=\log^{-2}(2+s_i)\); taking this grid more finely only adds \(O(\log\log(2+s_i))\) to the logarithm of the number of tests. Use value threshold \(C'\mathfrak f(s_i)\) on that grid and the usual normalized increments at refinement \(j\): in unnormalized units their thresholds are \(C'\sqrt{\xi_i}\,2^{-j/2}\sqrt{s_i+j}\). Their total is \(O(\mathfrak f(s_i))\), since the chain **starts** at \(\xi_i\). Starting instead at unit mesh and merely switching the value bound would lose the logarithm in the first increments. Markov with moments of order comparable to \(s_i+j\) makes all reference failure probabilities summable as in the two original laws. Fill the last cells using the original derivative test at a polynomially fine grid in the adaptive setting, or the original exponentially fine stop and trivial derivative bound in the preassigned setting. With the same budgets this gives
\[
    |P_\chi(\tau\pm y/L)|\ll
    \mathfrak f(1+D_0+\log(1/L)) + \sqrt{\log(2+|y|)}
       \qquad (|y|\le 2B^{10}).
\]
The first term uses \(\mathfrak f(a+b)\le\mathfrak f(a)+\sqrt b\) for \(a\ge1,b\ge0\). In the adaptive case the same binary entropy inequality transfers the exceptional set. In the bank case the geometric union still gives \(O_A(L^A)\).

## 3. Return to the optimized window

The curvature-to-mass step of the preceding proofs now charges \(O(L^2[\mathfrak f(1+D_0+\log(1/L))+\sqrt{\log(2+|y|)}])\) per unit profile mass. Its flat part is \(o(1)\); the remaining weighted part is handled by the original prefilter and logarithmic tightness. The first crude comparison up to the polynomial cutoff still costs at most \(o(1)+O(\sqrt{\log B})\) per unit mass and so establishes the same mass and near-minimizer comparison before the second filter. The zero-displacement, aliasing, algebraic shift, and gamma terms have not been changed. The density input remains [Montgomery's fixed-modulus bound as stated by Dickinson](https://arxiv.org/abs/2211.06264), not a density bound for the pinned subfamily at the free modulus.

**Archive transfer.** [S55](../../00-navigation/S55.md) separates a true weighted CRT lift from an inference based on total modulus; here the frozen factor still contributes no off-diagonal cancellation. [S127](../../00-navigation/S127.md) distinguishes the correct metric lattice from a superficially larger ambient parameter: this time charging the actual prime set rather than all integers is where the logarithm comes from. [S226](../../00-navigation/S226.md) separates scalar data from the sidecar needed to reverse a graft; here the sharper scalar value estimate does not replace the prime increment chain, which must use its own starting scale.

The replay tests exact diagonal and distinct-prime moment accounting by two integer methods. The logarithmic envelopes and the window bounds are analytic.

```js
const ok=(x,s)=>{if(!x)throw Error(s)};
function choose(n,k){let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);return z;}
const primes=[2n,3n,5n,7n],cases=[];
for(let r=1;r<=primes.length;r++)for(let s=1;s<=6;s++){
 const wt=primes.slice(0,r).map((_,i)=>BigInt(2*i+1)),Q=new Map([[1n,1n]]);
 for(let j=0;j<s;j++){
  const N=new Map;for(const [u,c] of Q)for(let i=0;i<r;i++){
    const v=u*primes[i];N.set(v,(N.get(v)??0n)+c*wt[i]);
  }
  Q.clear();for(const a of N)Q.set(...a);
 }
 const M=[1n,...Array(s).fill(0n)];
 for(const a of wt)for(let j=s;j>=1;j--)
  for(let k=1;k<=j;k++)M[j]+=choose(j,k)**2n*a**BigInt(2*k)*M[j-k];
 ok(M[s]===[...Q.values()].reduce((a,b)=>a+b*b,0n),"exact diagonal");
 if(r>=s){
  let e=[1n,...Array(s).fill(0n)];
  for(const a of wt)for(let j=s;j>=1;j--)e[j]+=a*a*e[j-1];
  let f=1n;for(let j=1;j<=s;j++)f*=BigInt(j);
  ok(M[s]>=f*f*e[s],"distinct-prime submoment");
 }
 cases.push([r,s]);
}
console.log({primeMomentCases:cases.length});
```
