# A fixed field has an exact Haar law for the Habiro jump

The [rational-spectrum result](./fermat_habiro_cyclotomic_jump_rational_spectrum_20261211.md) lets the local field vary. Here the field is fixed. Its *single best cyclotomic approximation radius*, together with ordinary ramification and residue size, determines the entire law. The radius cannot be reconstructed from cyclotomic depth, ramification index and residue size alone.

Normalize \(v(p)=1\), for odd \(p\). Let \(F/\mathbf Q_p\) be finite with absolute ramification \(e\) and residue cardinality \(Q\). Fix \(J\ge0\), \(b=1/(p-1)\), \(a=b/p^J\), and suppose \(m=ea\in\mathbf Z\), so the shell \(v(q-1)=a\) is nonempty. Sample \(q\) by additive Haar measure conditioned on that shell. Define
\[
 D=v(q^{p^{J+1}}-1)-pb,\quad
 X=\max_{\eta\ {\rm primitive}\ p^{J+1}}v(q-\eta),\quad
 R=\sup_{q'\in F}v(q'-\zeta)
\]
for any one primitive \(p^{J+1}\)-th root \(\zeta\). The radius \(R\) is independent of \(\zeta\). Set
\[
 g(x)=x+\sum_{j=1}^{J}\varphi(p^j)\min(x,b/p^{j-1}),\qquad
 r(x)=\min(J+1,\lceil g(x)-b\rceil)\quad(x>a).
\]
Then for \(x>a\) the **exact upper tail** is
\[
 \Pr\{D\ge g(x)-b\}
 =\Pr\{X\ge x\}
 =\mathbf1_{\{x\le R\}}\;
   \frac{(p-1)p^{r(x)-1}}{Q-1}\,Q^{\,m+1-\lceil ex\rceil}. \tag{1}
\]
It includes the left-continuous contact at any integer jump. A finite \(R\) is attained and can be read off from coordinates in one finite extension. In particular
\[
 \Pr\{D>0\}=
 \begin{cases}
 (p-1)/(Q-1),&\mu_p\subset F,\\
 0,&\mu_p\not\subset F .
 \end{cases} \tag{2}
\]
This is a law of ordinary local-field models, not of points on the analytic Habiro chart.

## Counting the balls

For \(x>a\), contacts are governed by \(g(x)\) as in the rational-spectrum result: a close primitive root fixes a unique \(p\)-th root \(\eta=\zeta^{p^J}\), and all the other possible \(\eta\)'s lie too far away. Conversely a positive \(D\) gives a close primitive root in that fiber. The balls of radius condition \(v(q-\zeta)\ge x\), centered at all primitive \(p^{J+1}\)-th roots, are either identical or disjoint by the ultrametric inequality. They occur in exactly \((p-1)p^{r(x)-1}\) distinct classes: each has \(p^{J+1-r(x)}\) centers, including the larger cluster precisely at equality.

All these balls meet \(F\) or none do. Indeed if two primitive roots are related by an exponent \(u\) prime to \(p\), the power map \(q'\mapsto(q')^u\) on principal units in \(F\) preserves the valuation of the difference from a primitive root with the corresponding power. This follows by factoring the difference of \(u\)-th powers and reducing the quotient to \(u\ne0\) in the residue field. A power inverse modulo \(p^{J+1}\) supplies the reverse inequality for the best radii. There is no loss in restricting the radius supremum to principal units since \(q'=1\) attains \(a>0\).

Each nonempty intersection is a full additive coset of \(\mathfrak m_F^{\lceil ex\rceil}\) and it lies in the shell, since \(x>a\). Divide its Haar mass \(Q^{-\lceil ex\rceil}\) by shell mass \((Q-1)Q^{-m-1}\) and count the balls. This proves (1). In particular the close-ball label is uniform conditional on passing any given threshold, which is stronger than knowing the tail alone.

## Reading the missing radius

Put \(E=F(\zeta)\) and take a uniformizer \(\theta\) of \(E\). Let \(u_i\) lift a basis of \(k_E/k_F\), taking \(u_1=1\), and let \(h=e(E/F)\). Write
\[
 \zeta=\sum_{0\le j<h,i} c_{ji}\theta^j u_i .
\]
This is a basis over \(F\): for distinct \(j\) the valuations modulo \(v(F^\times)\) differ, and within a fixed \(j\) reduction of the terms of least valuation uses the residue-basis independence. Hence every sum has valuation the minimum of its summand valuations, and the basis has the correct cardinality \(h[k_E:k_F]\). For valuation and residue notation, see [MIT local-field notes](https://math.mit.edu/classes/18.785/2021fa/LectureNotes11.pdf).

Subtracting any \(q'\in F\) affects only \(c_{01}\), so
\[
 R=\min_{(j,i)\ne(0,1)} v(c_{ji}\theta^ju_i),
\]
with an empty/nonexistent nonzero minimum equal to infinity. A maximizer is \(q'=c_{01}\). In particular if \(q_*\) is a closest approximation then for every \(q\in F\),
\[
 v(q-\zeta)=\min\big(R,v(q-q_*)\big);
\]
the tie case follows by optimality. Consequently the only possible positive contact values are lattice values in \((a,R)\) and the cutoff \(R\) if \(a<R<\infty\). The mass at a candidate \(x\) is the difference between (1) at \(x\) and its right-hand limit. The cutoff itself, when finite and positive, always occurs.

For (2), positivity already forces \(\mu_p\subset F\) by uniqueness of the close \(p\)-th root. Conversely suppose \(\eta=\zeta^{p^J}\in F\). For a uniformizer \(\pi\) of \(F\), the residue of \((\zeta-1)/\pi^m\), raised to \(p^J\), equals the residue of \((\eta-1)/\pi^{mp^J}\): the successive binomial terms of degree \(p\) strictly dominate up to level \(J\). The latter residue is in \(k_F\). Finite fields are perfect, so this leading residue already lifts to \(F\), proving \(R>a\). Putting \(x\) just above \(a\) in (1) gives (2).

## Same field invariants, different extinction depths

At \(p=3,J=1\), compare two fields with \(e=6,Q=3\) and depth 1. The diagonal unramified twist of the preceding result (\(N=2,L=1\)) realizes \(R=1/2\), with largest jump 1. By contrast take
\[
 F=\mathbf Q_3(\eta,t),\qquad \eta^3=1,\quad \eta\ne1,\quad t^3=\eta-1 .
\]
The latter cubic is Eisenstein over \(\mathbf Q_3(\eta)\). For \(\zeta^3=\eta\), put \(y=\zeta-1\). Then \(v(y)=v(t)=1/6\) and
\[
 v(y^3-t^3)=v(-3y(1+y))=7/6 .
\]
The three roots \(t\eta^i\) have mutual distance of valuation \(2/3\). If any contact with \(y\) were at least \(2/3\), all three would be, contrary to the sum \(7/6\). Hence all three contacts are equal to \(7/18\). The distance from \(\zeta\) to \(1+t\) has valuation \(7/18\notin (1/6)\mathbf Z\), so no \(F\)-point can be closer: subtracting \(1+t\) from that point would give an \(F\)-element of valuation \(7/18\). In particular \(\zeta\notin F\), the depth is 1, and \(R=7/18\). The largest jump is \(g(R)-b=2/3\).

Formula (1) gives mass \(2/3\) at jump \(1/2\) in both fields. The remaining mass \(1/3\) is at jump \(1\) for the twist and \(2/3\) for the Eisenstein field. The finite extinction depth really is additional arithmetic information. This follows the same distinction between a finite count and its geometric addresses as [Hardy's projection-depth calculation](https://github.com/eliottcassidy2000/math/commit/5ce14f089d5dc4f32c9bef5612851ff442af6eb7).
