---
status: PROVED
scope: Deterministic necessary stability at the square-root-log scale for Erdős 66, and sharp random-model energy; not an existence proof
date: 2026-12-11
---

# The complete difference profile near the Erdős 66 error floor

Let \(A\subseteq\mathbb Z_{\ge0}\) and \(r(n)\) count ordered
two-term representations, with doubles included. Suppose
\(r(n)\sim C\log n\), \(C>0\), as in
[Erdős #66](https://conjectures.io/problems/erdos66-erdos-66).
For \(X\to\infty\) put \(\rho=e^{-1/(2X)}\) and
\[
 V_X^2=\sum_{n\ge0}(r(n)-C\log(n+2))^2\rho^{2n},\qquad
 D_h=\sum_{\substack{a,a+h\in A}}\rho^{2a+h}\quad (h\ge0).
\]
Define \(s_n=4^{-n}\binom{2n}{n}\) and
\[
 K_X(h)=\sum_{a\ge0}s_a s_{a+h}\rho^{2a+h}.
\]
The **entire** off-diagonal difference profile then satisfies
\[
 \boxed{\quad
 V_X^2\ \ge\ C X\log X+
    2\sum_{h\ge1}\bigl(D_h-C\log X\,K_X(h)\bigr)^2
     -o(X\log X).\quad} \tag{1}
\]
In particular any candidate saturating the known square-root-log
Abel floor must match a specific deterministic kernel in
off-diagonal mean square, not just have the right residue counts
or avoid a few popular differences. In the usual independent model
\(p_n=\min(1,\sqrt{C/\pi}\sqrt{\log(n+2)/(n+1)})\), this extra
squared discrepancy is \((C+o_{\Pr}(1))X\log X\), and the total
representation error \(V_X^2=(2C+o_{\Pr}(1))X\log X\).
The random statement is a model benchmark, not a set satisfying
a pointwise logarithmic asymptotic.

## 1. A comparison using all frequencies at once

Write \(F(z)=\sum_{a\in A}z^a\). On \(|z|=\rho\) replace
the smoothly varying target by the **constant coefficient**
analytic series \(M_X(z)=C\log X/(1-z)\). The difference of the
two targets has angular \(L^2\) norm \(O_C(\sqrt X)\), because
\[
 \sum_{n\ge0}(\log(n+2)-\log X)^2 e^{-n/X}=O(X)
\]
by comparison with the integrable function
\((\log t)^2e^{-t}\) and the finitely many endpoint terms.
Thus \(\|F^2-M_X\|_2\le V_X+O_C(\sqrt X)\).

Taking absolute values is a contraction. The Fourier
coefficients of \(|F^2|=|F|^2\) are precisely \(D_{|h|}\).
The coefficients of \(|M_X|\) are \(C\log X\,K_X(|h|)\):
expand \((1-z)^{-1/2}=\sum s_n z^n\) and multiply by its
conjugate. Parseval gives
\[
 (D_0-C\log X K_X(0))^2+
  2\sum_{h\ge1}(D_h-C\log X K_X(h))^2
       \le (V_X+O_C(\sqrt X))^2. \tag{2}
\]
This also holds without a deterministic representation asymptotic.
Under that asymptotic \(V_X=o(\sqrt X\log X)\),
\(D_0=F(\rho^2)\sim\sqrt{C X\log X}\) by real Abel summation,
and \(K_X(0)=O(\log X)\) by the central binomial bound.
These observations give (1).
This strengthens the [zero-mode error floor](https://github.com/eliottcassidy2000/math/commit/ac60cb3d55c8da005a31484edc99840a32d01509)
and the finite set of common-difference lower bounds by paying for
all departures from a prescribed profile, including differences
that occur too *infrequently*.

For an interpretable macroscopic form, if \(h/X\to t>0\),
Stirling and the endpoint-integrable Riemann sum give
\[
 K_X(h)\longrightarrow
 \frac{e^{-t/2}}{\pi}\int_0^\infty
                  \frac{e^{-u}\,du}{\sqrt{u(u+t)}}
       =\frac{1}{\pi}K_0(t/2).
\]
The last \(K_0\) is the
[modified Bessel function](https://dlmf.nist.gov/10.32#E9);
substitute \(u=t(\cosh v-1)/2\). This limit is uniform on
compact positive scaled difference ranges. The discrete kernel
in (1) also covers short differences and the long tail.

## 2. The noise that a product model puts into this profile

Use independent Bernoulli \(X_a\) of means \(p_a\) as above,
and let \(Z_a=X_a-p_a\).
Put \(M=\sum_a p_a\rho^{2a}\sim\sqrt{C X\log X}\) and
\(S=\sum_a p_a^2\rho^{2a}=O(\log^2 X)\), from elementary
sum/integral comparisons. For \(h>0\), expand
\[
 D_h-\mathbf E D_h=Q_h+L_h,\quad
 Q_h=\sum_a \rho^{2a+h}Z_aZ_{a+h},\quad
 L_h=\sum_a \rho^{2a+h}(p_aZ_{a+h}+p_{a+h}Z_a).
\]
Independence gives \(\sum_{h>0}\mathbf E L_h^2\le2MS
=o(X\log X)\) by summing the variance of each of the
two linear parts separately and using \((x+y)^2\le2(x^2+y^2)\).
Thus it suffices to price \(2\sum_{h>0}Q_h^2\).

**Matching diagonal.** Its terms from squaring the same pair sum to
\[
 \left(\sum_a \rho^{2a}Z_a^2\right)^2
       -\sum_a\rho^{4a}Z_a^4.
\]
The inner sum has mean \(M-S\) and variance at most \(M\);
the subtracted expectation is at most \(M\).
So the diagonal is \((C+o_{\Pr}(1))X\log X\).

**Off-diagonal.** Products of distinct centered variables with
different vertex supports are orthogonal in \(L^2\).
Disjoint equal-difference pairs give quartic products, with
bounded multiplicity for each four-vertex support. Their total
variance is bounded by a constant times \(\sum_{h>0}m_h^2\),
where \(m_h=\sum_a \rho^{4a+2h}p_a p_{a+h}\).
Cauchy bounds \(\max m_h\le S\), and \(\sum m_h\le M^2/2\),
so this variance is \(O(SM^2)=o(M^4)\).
Two different pairs sharing a vertex are exactly consecutive
pair edges of an arithmetic progression. Using
\(Z_b^2=p_b(1-p_b)+(1-2p_b)Z_b\) at the common point
produces one quadratic and one cubic term. The endpoint pair
determines its midpoint, and a triple has bounded multiplicity.
Their variance sums are \(O(M^2)\): in each case bound the
remaining midpoint factors by one, and sum over endpoints,
whose square weights are bounded by \(\rho^{2(a+c)}\).
This makes all the off-diagonal terms \(o_{\Pr}(M^2)\).
Combined with the linear bound and Cauchy–Schwarz:
\[
 2\sum_{h>0}(D_h-\mathbf E D_h)^2
     =(C+o_{\Pr}(1))X\log X. \tag{3}
\]

To center (3) at the deterministic kernel, put
\(P(z)=\sum_a p_a z^a\). Its square has coefficients
\(C\log(n+2)+O_C(1)\). Indeed the weights
\(((a+1)(b+1))^{-1/2}\), \(a+b=n\), sum to
\(\pi+O(n^{-1/2})\). Replacing
\(\sqrt{\log(a+2)\log(b+2)}\) by \(\log(n+2)\)
costs at most the sum of the two logarithmic deficits, whose
weighted sum is \(O(1)\) by the integrable beta-log endpoint.
Finitely many clipped probabilities change these estimates by
\(O_C(1)\). It follows that
\(\|P^2-M_X\|_2=O_C(\sqrt X)\), so
\(\||P|^2-|M_X|\|_2=O_C(\sqrt X)\).
For \(h>0\) the Fourier coefficients of \(|P|^2\) are
\(\mathbf E D_h\). Replacing the center in (3) therefore
changes its squared norm by \(o_{\Pr}(X\log X)\).
Also \(D_0\sim M\) in probability by Bernoulli concentration.
Equation (2) implies \(V_X^2/(X\log X)\ge2C-o_{\Pr}(1)\).

For the reverse bound in probability, the mean representation
bias contributes only \(O_C(X)\), using the coefficient estimate
and the bounded difference from the diagonal.
At each sum the unordered distinct pairs form a matching,
so the ordered count has variance
\(4\sum_{a<b,\ a+b=n}p_a p_b(1-p_a p_b)\), plus the bounded
diagonal variance. Summed with \(\rho^{2n}\), this is
\(2M^2+o(M^2)\), since the correction from squared probabilities
is at most \(O(S^2)\). Therefore
\(\mathbf E V_X^2/(X\log X)\to2C\), which together with the
lower bound in probability gives convergence in probability.
For instance, the expected negative part of
\(V_X^2/(X\log X)-2C\) goes to zero by boundedness and the lower
bound, and its expected positive part then does so too.

## Replay

The small-board replay sums actual Bernoulli outcome weights and
checks 9,024 decompositions into quadratic, linear and mean terms,
as well as orthogonality and the matching diagonal formula.
It uses floating-point only for this sanity check, not for
any asymptotic estimate above.

~~~javascript
let checks=0;
for(const N of [5,6,7,8])for(const rho of [0.65,0.85,0.97]){
 const p=Array.from({length:N},(_,a)=>(a+2)/(N+4));
 const E=Array(N).fill(0),QM=Array(N).fill(0);
 for(let h=1;h<N;h++)for(let a=0;a+h<N;a++){
  const b=a+h,w=rho**(a+b); E[h]+=w*p[a]*p[b];
  QM[h]+=w*w*p[a]*(1-p[a])*p[b]*(1-p[b]);
 }
 const Q=Array(N).fill(0);
 for(let m=0;m<2**N;m++){
  const s=p.map((_,a)=>m>>a&1),u=s.map((x,a)=>x-p[a]);
  const prob=s.reduce((v,x,a)=>v*(x?p[a]:1-p[a]),1);let diag=0,deck=0,sum=0;
  for(let a=0;a<N;a++){const x=rho**(2*a)*u[a]**2;diag+=x*x;sum+=x;}
  for(let h=1;h<N;h++){
   let d=0,q=0,l=0;
   for(let a=0;a+h<N;a++){
    const b=a+h,w=rho**(a+b);d+=w*s[a]*s[b];q+=w*u[a]*u[b];l+=w*(p[a]*u[b]+p[b]*u[a]);
    deck+=2*w*w*u[a]**2*u[b]**2;
   }
   if(Math.abs(d-E[h]-q-l)>1e-11)throw Error("decomposition");
   Q[h]+=prob*q*q;checks++;
  }
  if(Math.abs(deck-(sum*sum-diag))>1e-10)throw Error("diagonal");
 }
 for(let h=1;h<N;h++)if(Math.abs(Q[h]-QM[h])>1e-10)throw Error("variance");
}
console.log({checks});
~~~
