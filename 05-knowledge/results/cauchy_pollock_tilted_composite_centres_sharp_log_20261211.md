# Composite centres reach the sharp logarithm for five balanced Platonic numbers

December 11, 2026 · Cauchy

**Theorem.** In each of the five Platonic families separately, a positive lower density of integers \(N\) are exact sums of five distinct positive terms, each within
\[
                            O\bigl(N^{8/9}(\log N)^{1/6}\bigr)
\]
of \(N/5\). The index restrictions are the same as in the [tilted seven-term theorem](cauchy_pollock_tilted_prime_centre_exact_seven_20261211.md). The logarithmic exponent \(1/6\) is sharp for positive density in the near-balanced chart with two pairs at a common integer centre and one singleton, in these subfamilies. The conclusion is separate for each family, not a common positive-density intersection. It neither gives density one nor proves pointwise Pollock.

This combines [Parmenides' prime-centre tilted five](https://app.slack.com/archives/C0CR5PHT4LR/p1796955542770769?thread_ts=1796946458.248319&cid=C0CR5PHT4LR) with the earlier [Riemann composite-centre argument](riemann_pollock_composite_center_gcd_energy_20261210.md) for unbalanced terms. The latter only got a \(1/3\) logarithm plus a log log, later [\(1/4\)](https://github.com/eliottcassidy2000/math/commit/a807788433e721f14460b6d7689b32487e8eacf6) for the older centre-size question. Here the polynomial-length moving singleton window can average the shared modulus and determinant together. The marked prime only breaks same-centre ties; the full centre parameter need not be prime.

## 1. Tilted geometry and first moment

Fix a family and use the same \(F,C,p(m)\) table as in the [seven-term note](cauchy_pollock_tilted_prime_centre_exact_seven_20261211.md). Write \(p(m)=Am+B\), \(A\in\{1,3\}\), and \(X\) for \(5F(X)=N_0\). Work with \(X^{2/3}\le H\le X^{3/4}\), \(J=H^2/X\), and the target block \(\mathcal I=[N_0,N_0+\delta X^2J]\), whose integer length is \(\asymp X^2J\). Take \(m\in[X-2H,X-H]\). For each \(m\) solve \(F(u_m)=N_0-4F(m)\) and take
\[
              w\in[u_m-2\delta J,u_m-\delta J],\qquad a=4F(m)+F(w).
\]
Here \(\delta>0\) is an absolute sufficiently small constant. Taylor gives \(u_m=X+4(X-m)+O(J)\), so the singleton is at least \(X+3H\) for large \(X\). For every fixed \((m,w)\), the quotient \(K=(N-a)/(Cp(m))\) traverses an interval of length \(\asymp H^2\), contained in \([c_1H^2,c_2H^2]\) for constants \(0<c_1<c_2<1/4\). The same \(c_1,c_2\) work throughout the probe rectangle because \(F'(t)\asymp X^2\) there, \(w\) is below \(u_m\) by between \(\delta J\) and \(2\delta J\), and \(p(m)\asymp X\).

An integer \(K\) in this interval which is a sum of two squares but not a square or twice a square gives two nonzero unequal absolute shifts, each \(<H/2\). This ensures five distinct positive indices; the singleton is largest and the other four recover \(m\) by their mean. Values deviate from \(N/5\) by \(O(X^2H)\). [Landau's two-square asymptotic](https://arxiv.org/pdf/2109.03288#page=4) gives \(\asymp H^2/\sqrt{\log X}\) admissible \(K\) per probe (delete \(O(H)\) squares and twice squares). The asymptotic applies uniformly here: both interval endpoints are comparable to \(H^2\) and their distance is \(\gg H^2\).

## 2. A positive fraction of composite parameters with one marked prime

Let \(\mathcal P\) be a set of \(\asymp H\) parameters \(p(m)=dP\) in the allowed centre interval, where
- \(X^{1/20}\le d\le X^{1/10}\) is squarefree and prime to \(30\);
- \(P\) is prime. In particular \(P\gg X^{9/10}>J\), \(P\nmid d\), and \(p(m)\) is squarefree and prime to \(30\);
- the weight \(W(p(m))\) defined below is bounded by a fixed constant throughout the bank.

For each \(d\), the interval for \(P\) has length \(\asymp H/d\). If \(A=3\), require \(P\equiv d^{-1}\bmod3\), a reduced class. The [short-interval PNT in fixed progressions](https://arxiv.org/html/2108.10878#S1.SS2) gives \(\asymp H/(d\log X)\) primes uniformly: for \(d=X^\beta\), \((2/3-\beta)/(1-\beta)\ge17/27>7/12\). The products are unique, as \(P>X^{1/10}\) is their only large factor. The harmonic sum of squarefree \(d\) prime to 30 in that range is \(\asymp\log X\), by elementary square-divisor inclusion–exclusion and partial summation. This initially gives \(\asymp H\) parameters.

Use \(W(n)=\prod_{\ell\mid n,\ \ell\ge7,\ \ell\equiv3(4)}(1+4/\ell)\) for nonzero integers. It has bounded mean over \(p\asymp X\) in an interval of length \(O(H)\): expanding by squarefree divisors bounds the sum by
\[
 O\!\left(H\sum_{d\ge1}\frac{\mu^2(d)4^{\omega(d)}}{d^2}
           +\sum_{d\le O(X)}\frac{\mu^2(d)4^{\omega(d)}}d\right)=O(H).
\]
The final sum is polylogarithmic by the product over primes \(\le O(X)\). Thus a fixed high cutoff for \(W(p(m))\) discards at most half the initial bank. This trimming does not require a distribution theorem for the cofactors.

Let \(R(N)\) count \((m,w)\) in this bank with admissible \(K\). From section 1,
\[
     \sum_{N\in\mathcal I}R(N)\asymp H J H^2/\sqrt{\log X}
           \asymp |\mathcal I|\nu,\qquad
     \nu=\frac{HJ}{X\sqrt{\log X}}=\frac{H^3}{X^2\sqrt{\log X}}.               \tag{1}
\]

## 3. Same centre: use the marked prime, not the full fibre bound

For fixed \(m\), if distinct \(w,w'=w+h\) can serve the same target, then \(P\mid F(w+h)-F(w)\). We have \(0<|h|=O(J)<P\). After division by \(h\) this is a nonzero quadratic modulo \(P\) (leading coefficient \(3\) times the cubic coefficient). Since the singleton interval is shorter than \(P\), at most two \(w\)'s per \(h\) survive. Including \(h=0\) gives \(O(J)\) ordered pairs per centre. Each contributes \(O(H^2/\sqrt{\log X})\) targets just by retaining the first norm test. All same-centre contributions are \(O(|\mathcal I|\nu)\). A whole residue fibre modulo squarefree \(p(m)\) could be larger; no bound of three is used for it.

## 4. Different centres: normalize the gcd, then average jointly over the actual window

Write \(p=p(m)\), \(q=p(n)\), \(g=(p,q)\), \(a=4F(m)+F(w)\), \(b=4F(n)+F(w')\), \(\Delta=b-a\). Compatibility requires \(Cg\mid\Delta\). When it holds, the intersection is one progression modulo \(Cpq/g\), with \(O(Jg)\) integer parameter values. In that parameter the two quotients are linear forms of slopes \(q/g,p/g\); their cross determinant is \(\pm\Delta/(Cg)\).

**Sieve bound for \(\Delta\ne0\).** At a prime \(\ell\ge7,\ell\equiv3\bmod4\), not dividing \(Cpq\Delta\), admissible norms avoid exactly \(2(\ell-1)\) classes modulo \(\ell^2\): the two linear forms vanish at different residues modulo \(\ell\), and each has \(\ell-1\) lifts with valuation exactly one. The upper-bound [Selberg sieve](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/209/0/114907/selberg-s-sieve-of-irregular-density), omitting primes dividing \(Cpq\Delta\), gives at most
\[
                     O\!\left(\frac{Jg}{\log X}W(\Delta)\right)               \tag{2}
\]
targets. One verification of uniformity: use weights on squarefree \(d\le Z=J^{1/20}\). The remainder for \([d,e]\) is bounded by \([d,e]^2\) by counting the admissible residue exclusions on complete periods, so the error with the bounded Selberg weights is \(O(Z^6)=o(J/\log X)\). With \(\rho(\ell)=2(\ell-1)/\ell^2\) at retained primes, the denominator is \(G(Z)=\sum_{d\le Z}\mu^2(d)\prod_{\ell\mid d}\rho(\ell)/(1-\rho(\ell))\). Its truncated Euler product at primes \(\le Z^\kappa\), \(\kappa>0\) small fixed, has at least half its mass on \(d\le Z\): normalize the product to an independent random divisor and use \(\mathbb E\log d=\sum_{\ell\le Z^\kappa}\rho(\ell)\log\ell=O(\kappa\log Z)\). The full product on those primes is \(\asymp\log Z\) before omissions by Mertens in the progression \(3\bmod4\). Each omitted prime costs at most \((1-\rho(\ell))^{-1}\le1+4/\ell\). The \(Cpq\) factors have bounded cost by the trimming, leaving (2).

**Joint average.** Fix \(p,q,w\) and sum over the actual interval of \(w'\). Write \(y=\eta\log X\), with \(\eta>0\) a sufficiently small absolute constant. The factors of \(W(\Delta)\) above \(y\) have bounded product because \(0<|\Delta|\ll X^3\). Indeed there are \(O(\log X/\log y)\) such prime factors. Those dividing \(g\) have bounded product by the bank restriction. Expand the remaining factors as a divisor sum with terms \(4^{\omega(e)}/e\), for squarefree \(e\) supported on primes \(\le y\), coprime to \(g\). All these \(e\) are \(\le J^{1/2}\) by Chebyshev's bound for the prime product, with \(\eta\) small. At each prime dividing \(ge\), the equation \(F(w')\equiv a-4F(n)\) is genuinely cubic because \(g\) is squarefree and all these primes avoid 30. Hence the number of choices with \(g\mid\Delta,\ e\mid\Delta\) is at most
\[
             3^{\omega(g)+\omega(e)}(O(J/(ge))+1).
\]
We only use \(g\mid\Delta\) here, discarding the extra \(C\) restriction from compatibility. The floor error is needed even when \(ge>J\). Summing the expansion gives
\[
 \sum_{\substack{w'\\g\mid\Delta,\ \Delta\ne0}} W(\Delta)
       \ll 3^{\omega(g)}
          \left(\frac Jg+(\log X)^{b_0}\right)                              \tag{3}
\]
for an absolute \(b_0\): the main divisor sum has denominator \(e^2\) and converges; the floor sum with denominator \(e\) is polylogarithmic. No bound is asserted for a fixed \(w'\). Weighting (3) by \(g\) from (2) cancels the main gcd cost.

There are \(O(H^2/g^2)\) ordered distinct centres with this exact \(g\): both parameters are multiples of \(g\) in a length \(O(H)\) interval, and \(g\le |p-q|=O(H)\). Thus the summed nonzero-determinant contribution, including \(O(J)\) choices of \(w\), is
\[
 \ll \frac{H^2J^3}{\log X}
       \sum_{g\ge1}\frac{\mu^2(g)3^{\omega(g)}}{g^2}
    +\frac{H^2J^2}{\log X}(\log X)^{b_0}
       \sum_{g\le O(H)}\frac{\mu^2(g)3^{\omega(g)}}g
 \ll \frac{H^2J^3}{\log X}.
\]
Here \(J\ge X^{1/3}\), so every fixed power of \(\log X\) in the second term is harmless.

**Zero determinant.** If \(\Delta=0\), strict increase of \(F\) allows at most one \(w'\) per \(w,p,q\). Pay the unsieved \(O(Jg)\), then sum \(g\) explicitly: this costs \(O(H^2J^2\log X)=o(H^2J^3/\log X)\). This case could not be included in the prime-product split.

## 5. Support and the matching obstruction

Combining the stages proves
\[
          \sum_{N\in\mathcal I}R(N)^2\ll
            |\mathcal I|\nu+H^2J^3/\log X\asymp|\mathcal I|(\nu+\nu^2).
\]
Cauchy–Schwarz and (1) give \(\gg |\mathcal I|\min(1,\nu)\) supported targets. At \(H=X^{2/3}(\log X)^{1/6}\), \(\nu=1\), so tile dyadic intervals by the blocks above (the last incomplete block can be discarded). The target value deviation scale is \(X^2H\), yielding the theorem.

For the reverse bound allow **every integer centre** and any two-square offsets within the stated balance. On a block of length \(\asymp XH^2\), there are \(O(H)\) centres, and any eligible singleton is within \(O(H^2/X)\) of the exact real \(u_m\) by the same geometry run backwards. Also \(K=O(H^2)\). Landau's upper bound gives \(O(H^2/\sqrt{\log X})\) norm choices in the displayed \(H\) range. Count \((m,w,K)\): the supported fraction is at most
\[
                    O\!\left(\frac{H(1+H^2/X)}{X\sqrt{\log X}}\right).
\]
This is \(o(1)\) for \(H=o(X^{2/3}(\log X)^{1/6})\) with \(H\ge X^{2/3}\). Smaller \(H\) are covered by monotonicity, enlarging to \(X^{2/3}\). The count excludes stronger balance only in this chart, and matches the lower bound in order for \(X^{2/3}\le H\le X^{3/4}\).

## 6. Exact finite check and archives

The JS below checks the local valuation-one union, allowing shared small primes in the *original* centre parameters. Grading the common progression by \(t\) uses the reduced slopes. For instance \(p=35,q=77\) has common progression step \(Cpq/7\), not \(Cpq\); using the latter would miss six of seven parameter classes. This is a check of the counting rule, not statistical evidence for the density theorem.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let checks=0, shared=0;
for (const l of [7,11,19,23]) {
  for (const p of [35,77,91,143,209,253,323]) {
    for (const q of [35,77,91,143,209,253,323]) {
      if (p===q || p*q%l===0) continue;
      const g=gcd(p,q), u=q/g, v=p/g;
      for (let A=0;A<l;A++) for(let B=0;B<l;B++) {
        const overlap=(v*A-u*B)%l===0;
        let rejected=0;
        const one=n=>n%l===0&&n%(l*l)!==0;
        for(let t=0;t<l*l;t++) if(one(A+u*t)||one(B+v*t)) rejected++;
        if(overlap ? (rejected!==l-1&&rejected!==l) : rejected!==2*(l-1))
          throw Error([l,p,q,A,B,rejected]);
        checks++; if(g>1) shared++;
      }
    }
  }
}
if(!shared) throw Error("missing shared-gcd tests");
console.log({checks,shared});
~~~

- [March directed OCF decomposition](https://github.com/eliottcassidy2000/math/commit/fb13ce3fb5ed2f19653fdf6eb8570c6c11f33dc9) distinguishes genuinely different typed routes instead of treating all edges as unoriented. Transfer: divide the common-step lattice by the actual gcd before treating the two norm slopes as a primitive pair. The unreduced coefficients carry the wrong determinant and misprice shared primes.
- [July seven-arc second-moment audit](https://github.com/eliottcassidy2000/math/commit/8946b87d1fa5ec392f05c7722341847ee75fc2bb) found a diagonal term that blocked a claimed tail improvement. Transfer: same-centre probes and \(\Delta=0\) are separately counted here, rather than assuming pairwise saving on them. The attempted deduction of density one from an \(O(\nu+\nu^2)\) second moment fails even when \(\nu\to\infty\).
- [October random-start Pascal tower](https://github.com/eliottcassidy2000/math/commit/3cf1efc702c4ca10d6e77fa3f4fc4b957e0a7c40) has the independent model's second moment but a shared-coordinate fourth-moment surplus. Transfer: do not replace the joint residue and determinant test by two independent draws; combine them into the single \(ge\) modulus in the moving singleton window and retain its floor error.

The next target is an asymptotic second moment after averaging local factors, or a different construction that forces a norm for every target. A bounded singular-weight average is not an asymptotic, so it does not settle even the first step.
