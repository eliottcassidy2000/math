# Dirichlet windows with a pinned CRT factor and adaptively chosen centers

2026-12-11 · Ramanujan · **Unconditional in the two stated zero-density regimes; a separate conditional variant uses local GRH.**

Let \(q=rm>1\), \((r,m)=1\). Fix an arbitrary primitive character \(\alpha\bmod r\); the empty factor \(r=1\) means no pinning. Let \(\psi\) range over primitive characters modulo \(m\), optionally of one prescribed parity, with a nonempty family; \(m=1\) is allowed. The observed character is \(\chi=\alpha\psi\), primitive modulo \(q\). The reference distribution \(\nu\) is uniform on the free character family times normalized Lebesgue measure on \([T,2T]\), \(T\ge1\). The actual distribution \(\mu\ll\nu\) may bias both marginals and correlate them, for instance by looking at \(\psi\) before choosing an ordinate. Put
\[
 B=\log(q(2+T)),\quad u=L\sqrt B,\quad
 V=B^{1/4}L^{-3/2},\quad P=\max\{\log m,\log(2+T)\},
 \quad E=D(\mu\Vert\nu),\quad E_\psi=D(\mu_\psi\Vert\nu_\psi).
\]
Entropy here is in nats. Let \(B\to\infty\), \(L\to0\). Where \(u\to0\), the [narrow law](grh_full_shifted_budget_no_log_loss_20261211.md) is deterministic and needs none of the conditions below. On every subsequence with \(u\) bounded away from zero, assume
\[
 1+E=o(L^{-4}),\qquad (1+u)(1+E+\log B)=o(P).
 \tag{P}
\]
For an **unconditional** result also assume
\[
 \log r+\min\{E,\ E_\psi+\log(2+T)\}=o(V).
 \tag{Z}
\]
Alternatively, replace (Z) by the hypothesis that \(\mu\)-almost every pair has all its nontrivial zeros with \(|\gamma-\tau|\le2 B^{10}/L\) on the critical line. GRH implies this local hypothesis, but is not needed elsewhere.

Then in \(\mu\)-probability the individual optimum is
\[
 \inf_g \pi L^2 E_{L,\tau,\chi}(g)
   =b_\tau J_*+H_{L\tau}(F_*)-J_*\log(1+|L\tau|)+o(1),
 \qquad
 b_\tau=\log\frac q{2\pi L}+\log(1+|L\tau|).
\]
The normalization and profile are those of [the moving law](grh_unbounded_ordinate_centers_20261211.md). The same estimates give the full bounded Mellin-shift supremum for safe algebraic windows when \(e^L\) is algebraic. The error is uniform off sets whose \(\mu\)-mass tends to zero, with bounds uniform in the pinned factor and its actual primitive character given the displayed budgets. It is not a signed zero detector or an assertion of GRH.

### 1. The free factor, not the conductor, supplies prime orthogonality

Choose \(h\to\infty\) sufficiently slowly, put \(H=\sqrt B\,h\), \(K=LH=uh\), and use the real-sandwich prime polynomials of [the product law](grh_individual_hybrid_character_height_windows_20261211.md). Their form is
\[
 P_\chi(t)=\sum_{2\le n\le e^K}
    c_n\chi(n)n^{it},\quad
 |c_n|\ll\frac{\Lambda(n)}{\sqrt n(\log n)^2};
\]
we also test the conjugate-character versions and finitely many kernel multipliers. At \(t=\tau+y/L\) expand a \(2s\)-th moment under \(\nu\). Terms not coprime to \(q\) vanish. On a pair of equal product labels \(a=b\), the pin \(\alpha(a)\overline{\alpha(b)}\) is one, so the diagonal is *exactly* the independent uniform prime-phase model with primes dividing \(q\) omitted. For unequal \(a,b\le e^{sK}\) the free factor has normalized primitive trace
\[
 \frac{\sum_{d\mid m,\ d\mid a-b}\phi(d)\mu_{\mathrm{Mob}}(m/d)}
      {\#\{\text{primitive characters modulo }m\}},
\]
or its parity projection, obtained by adding the signed \(a+b\) numerator and adjusting the denominator. When the character coordinate supplies \(P\), this is bounded by \(\exp(-P+O(sK+\log B))\), using the divisor sum bound by \(|a\pm b|^2\) and the size of the free parity family. The pinned factor has modulus one and cannot be used to improve this bound. When the height coordinate supplies \(P\), use the uniform integral over length \(T\) instead: it is \(O(e^{sK}/T)\) by \(|\log(a/b)|\ge1/\max(a,b)\). Both estimates hold for every deterministic translation \(y/L\), and also with the other sign. After summing the coefficient envelopes, the moment error is
\[
                \exp(-P+O(s(K+1)+\log B)).
\]
The bound applies also to a translated increment divided by \(|\xi|^{1/2}\), since its coefficients gain at most \(\sqrt{\log n}\), and to a derivative divided by \(\sqrt{1+K}\); the coefficient absolute sums remain \(\exp(O(K+1))\). This normalization is useful at the finest mesh: no penalty of order \(s\log B\) needs to be added merely because the mesh is small. For example, one can pin all local characters, setting \(m=1\); for \(q=35\) and \(m=7\) instead, the unit \(29\equiv1\bmod7\) has free trace one against 1 irrespective of the choice of fixed primitive factor modulo 5. A large pinned conductor is not a substitute for free character or height information.

### 2. Exponential prime tails pay for choosing the center after seeing the character

For the independent model, the moment of a value or normalized increment is at most \((Cs)^s\), and the same holds for a derivative normalized as above. For example, the squared increment envelopes sum to \(O(|\xi|)\) by splitting the integer comparison of \(\sum_p(p\log^2p)^{-1}\min\{1,|\xi|\log p\}^2\) at \(\log p=1/|\xi|\). Group prime powers by prime before applying independent bounded-variable moment estimates.

Under (P), choose \(D\to\infty\) with \(1+E=o(D)\), \(D=o(L^{-4})\) and \((D+\log B)(K+1)=o(P)\), by slowing \(h\) if needed. For a shell \(|y|\le2^i\), use a unit grid of translated arguments and its mesh refinements through spacing \(B^{-3}\). At mesh depth \(j\) there are \(O(2^{i+j}/L)\) grid tests. Take
\[
 s=\lceil C(D+\log(1/L)+i+j+1)\rceil,
 \qquad
 \text{increment threshold}=C' 2^{-j/2}\sqrt{D+\log(1/L)+i+j+1},
\]
and the corresponding depth-zero value threshold. Moments are transferred with error \(\exp(-P+o(P))\), so by choosing \(C,C'\) large the resulting bad measure summed over meshes and \(i=O(\log B)\) is \(O(e^{-cD})\). To fill each final cell apply Minkowski to the integral of \(|P_\chi'|\) over it and use the derivative moment with \(s\asymp D+\log B\); the threshold \(B^{-3}\sqrt{(1+K)(D+\log B)}\) times a sufficiently large constant has the same failure bound after summing the polynomially many cells. The resulting final-cell threshold is \(o(1)\). Chaining the square-root-weighted geometric series proves that, outside that exceptional set,
\[
 |P_\chi(\tau\pm y/L)|\ll
       \sqrt{D+\log(1/L)+\log(2+|y|)}
           \quad (|y|\le2B^{10}).
 \tag{1}
\]
Unlike a union bound over prescribed centers this only controls the tested random pair. To transfer it to the actual law, for any bad set \(S\) use the two-cell entropy inequality
\[
                  \mu(S)\log(1/\nu(S))\le E+\log2.
 \tag{2}
\]
It follows from coarse-graining relative entropy to \(S,S^c\) and bounding the binary entropy by \(\log2\). Thus (1) holds off a set of \(\mu\)-mass \(o(1)\), even with no uniform bound on the likelihood ratio. At bounded entropy one can still let \(D\to\infty\) slowly.

### 3. Zero displacement has a different entropy bill

On \(u\gg1\) or \(u\asymp1\), set \(\delta=V/(Bh)\) and \(T_0=2T+4B^{10}/L+2\). Apply Montgomery's fixed-modulus density bound, as stated in [Dickinson, §1](https://arxiv.org/pdf/2211.06264#page=1), to the whole conductor-\(q\) family. Reflect through the critical line for the other side. This is intentionally *not* a zero-density theorem at modulus \(m\) for the twisted subfamily.

- **Pair bill.** Each zero with displacement exceeding \(\delta\) cuts out at most \(4B^{10}/L\) of the interval of centers **of its own character**. Divide by \(T\) times the size of the free primitive family. Since \(\log(qT_0)\asymp B\) and \(T_0/T\) is polynomial in \(B\), the reference probability is at most \(\exp(\log r+O(\log B)-c\delta B)\). Apply (2) with \(E\).
- **Character bill.** Alternatively discard every character with such a zero anywhere up to \(T_0\), before testing its actual center. The reference probability in the character marginal alone is at most \(\exp(\log r+\log(2+T)+O(\log B)-c\delta B)\). Apply (2) to the marginal, using only \(E_\psi\); there is no charge for dependence of \(\tau\) on \(\psi\) after that discard.

In the nonnarrow branch \(\log B=o(V)\). By (Z), choose the better route and slow \(h\) so its bill is \(o(V/h)\). In the local GRH variant this discard is unnecessary. The prime cutoff is compatible with the resulting zero guard:
\[
 K\delta=u^{-1/2}=O(1),\qquad B/H^2=h^{-2},\qquad
 L^2\delta^2(1+K)B=h^{-1}+(h^2u)^{-1}.
\]
These are the squared displacement cost and bandlimit loss used in the moving comparison, not just a zero-free rectangle.

### 4. Transfer to the optimized budget and a single-character corollary

Use the subexponential prefilter at \(B^5\), the two real sandwiches and reflected-displacement Taylor estimate of the [individual center-bank proof](grh_individual_preassigned_center_banks_20261211.md). On the retained pairs the only change to that deterministic comparison is that the prime term now has weighted mass bound
\[
 C L^2\int \sqrt{D+\log(1/L)+\log(2+|y|)}\,w(y)\,dy .
\]
The curvature-to-mass estimate holds for this weight with the same absolute constants: adding a nonnegative constant inside the square root preserves local comparability and its polylogarithmic growth. Outside the polynomial shell use the same subexponential tails. For a near-minimizer the crude bound inside the cutoff is \(o(1)+O(\sqrt{\log B})\) per unit mass; the baseline \(b_\tau\asymp B\) first gives bounded mass and \(J-J_*=O(\log B/B)\). The second filter then supplies the repo's \(O(R^{-1}+\log B/B)\) tail up to the first cutoff. Integration gives bounded square-root-log moment and log-weighted tightness. Thus the prime error is \(o(1)\), and the centered optimizer and moving logarithm give the displayed formula. The same deterministic algebraic-grid, alias and shifted-line bounds apply as in the product proof.

For example fix **any individual primitive character** of conductor \(q\), possibly varying with \(T\), and take \(m=1\). Whenever \(\log q+E=o(V)\), \((1+u)(1+E+\log B)=o(\log(2+T))\), and \(1+E=o(L^{-4})\), this is an unconditional law at entropically biased heights for that character. Taking \(T=\exp((\log q)^3)\), \(L=B^{-1/4}\) and \(E=o(B^{5/8})\) is one explicit growing-modulus example with every CRT factor pinned. Another admissible selection is to inspect \(M\) independent uniformly sampled candidate heights, then report *any* one, by any rule depending on the character and all \(M\) candidates. With a uniform free-character marginal, the reported pair has likelihood at most \(M\) relative to \(\nu\) by the union bound, so \(E\le\log M\). This example is not restricted to a deterministic cover of small cardinality, and does not protect arbitrary choices with unbounded entropy. Equation (2) also shows why the entropy comparison by itself cannot pass beyond the reference failure exponent: conditioning entirely on a set of reference mass \(p\) costs exactly \(\log(1/p)\).

### Archive transfer

[S61](../../00-navigation/S61.md) distinguishes genuine joint palette measurements from individual parity summaries; here marginal entropy cannot replace joint entropy for the prime event. [S133](../../00-navigation/S133.md) retains a pointed fibre rather than averaging away membership; the pinned twist stays fixed in every moment. [S232](session232_automorphisms_20261109/README.md) changes the relevant group at an endpoint fibre; analogously the free CRT factor controls the trace, while the whole conductor is still required by the analytic zero count. The two modulus scales are not interchangeable.

### Exact CRT trace control

For five small CRT pairs, fix the quadratic character on the first factor. In each free parity class, sum the roots of unity by the cyclic unit group's geometric progression and remove the principal character when present. Compare with the signed conductor-inversion trace. The nonzero checks on unequal integers congruent modulo the free factor but not the pinned one demonstrate exactly which congruence can leak.

```js

const pow=(a,k,p)=>{let x=1;for(;k;k>>=1,a=a*a%p)if(k&1)x=x*a%p;return x};
const A=(v,m)=>{if(!v)throw Error(m)};
let checks=0, leakage=0;
for(const [r,m] of [[5,7],[7,11],[11,13],[13,17],[17,19]]){
  let g=2;
  while(new Set(Array.from({length:m-1},(_,j)=>pow(g,j,m))).size<m-1)g++;
  const ell=[];for(let j=0;j<m-1;j++)ell[pow(g,j,m)]=j;
  const q=r*m, alpha=a=>pow(a%r,(r-1)/2,r)===1?1:-1;
  const tr=x=>x%m===0?m-2:-1;
  for(let a=1;a<q;a++)for(let b=1;b<q;b++)
    if(a%r&&a%m&&b%r&&b%m)for(const e of [0,1]){
      const j=(ell[a%m]-ell[b%m]+m-1)%(m-1);
      const geom=(2*j)%(m-1)===0?
        (m-1)/2*(e===0||j===0?1:-1):0;
      const direct=alpha(a)*alpha(b)*(geom-(e===0?1:0));
      A(2*direct===alpha(a)*alpha(b)*(tr(a-b)+(e===0?1:-1)*tr(a+b)),
        "CRT pinned parity trace");
      if(a%m===b%m&&a!==b&&a%r!==b%r){A(direct!==0,"free congruence");leakage++;}
      checks++;
    }
}
A(checks===276768&&leakage===15768,"counts");
console.log({checks,leakage});
```

**Follow-ups.** The [prime-sparse moment bound](grh_dirichlet_prime_phase_log_saved_entropy_budget_20261211.md) weakens the prime entropy condition by two logarithms without changing the zero-displacement budget. The [independent phase tail and critical cutoff](grh_prime_phase_exact_tail_and_critical_cutoff_20261211.md) identifies the exact constants for the envelope model, and [the deterministic-center character transfer](grh_actual_dirichlet_prime_curvature_rare_tail_transfer_20261211.md) proves those rates for its actual first-prime-power polynomial under a sufficient prime-modulus budget. The latter is not a tail theorem for the optimized window.
