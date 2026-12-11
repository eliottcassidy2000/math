# Full pencils in relative norm-class banks: subfields at low degree, a Fermat cubic at high degree

Continue [the all-characteristic norm-class denominator](https://app.slack.com/archives/C0CR5PHT4LR/p1797024902357199) and [Euler's higher-rank extension](https://app.slack.com/archives/C0CR5PHT4LR/p1797024918996509). The read denominator is \(q\); here we classify or count the full projective subspaces that do or do not account for it.

Let \(E=\mathbb F_{q^m}\subset K=\mathbb F_{q^{mr}}\), \(D=\{[x]\in\mathbb P_{\mathbb F_q}(K):N_{K/E}(x)\in\mathbb F_q^\times\}\), and \(H\) its multiplicative preimage in \(K^\times\). Other norm classes differ by scaling and have the same answers.

## When r is at most q: all maximal subspaces are subfield cosets

Let \(d=r_{\perp m}\), the largest divisor of \(r\) coprime to \(m\). Two distinct points \([x],[y]\in D\) lie on a full line in \(D\) **if and only if** \(y/x\in\mathbb F_{q^d}\). The maximal full subspaces are therefore the disjoint translates \(x\,\mathbb F_{q^d}\) projectivized, with \(x\in H\), of vector dimension \(d\). A pencil exists exactly when \(r\) has a prime divisor not dividing \(m\). A line meeting \(D\) but not contained in it has at most \(r\) points of \(D\).

Normalize a chosen point to 1 and put \(w=y/x\). A full line requires \(P_w(t)=N_{K/E}(t+w)\in\mathbb F_q\) at all \(t\in\mathbb F_q\). The polynomial is monic of degree \(r\); applying Frobenius to its coefficients and subtracting gives degree at most \(r-1\). Since \(r\le q\), it vanishes identically. Equivalently, expand the coefficients in a basis of \(E\) over \(\mathbb F_q\) beginning with 1. If a nonbase coordinate polynomial is nonzero its degree is at most \(r-1\), giving the intersection bound after adding the point at infinity.

Let \(g=[\mathbb F_q(w):\mathbb F_q]\). The distinct roots of \(P_w\) are the negatives of the \(q^m\)-conjugates of \(w\). If \(P_w\) is in \(\mathbb F_q[t]\), this set must also contain all \(q\)-conjugates. Thus \(\gcd(g,m)=1\). Then its \(g\) distinct roots form one relative orbit, so \(g\mid r\) and \(w\in\mathbb F_{q^d}\). Conversely the relative Frobenius generates the full Galois action on \(\mathbb F_{q^d}\), and for each \(w\) there the norm polynomial is the absolute minimal polynomial to the power \(r/g\). Hence all lines in a translate of this subfield remain in \(D\). Any full subspace through a point \(x\) has all ratios in the same subfield by the line test. This proves maximality and disjointness.

## Binary cubic-norm tower: a phase change detected by an elliptic curve

Take \(q=2,m=2\) and allow every \(r\ge1\). Then the number of full projective lines of \(D\) through any fixed marked point is exactly
\[
 \frac{4^r-8-2(-2)^r}{18}.
\]
In particular the first values are \(0,0,4,12,60,220\). Already \(r=3\) gives four lines although the subfield mechanism gives only three. At \(r=4\) it gives twelve even though \(r_{\perp m}=1\). Thus the low-degree hypothesis is genuinely structural, not just a proof convenience.

Here \(H\) is the index-three subgroup of \(\mathbb F_{4^r}^\times\), i.e. the cubes. A line through the mark 1 is represented twice by elements \(w\ne0,1\) with \(w\) and \(1+w\) both cubes. A nonzero pair \(u^3+v^3=1\) on the Fermat cubic maps to such a \(w=u^3\) with exactly nine preimages. The smooth projective Fermat cubic has 9 points over \(\mathbb F_4\): six with one affine coordinate zero, and three at infinity. Its trace is \(-4\) and its two Frobenius eigenvalues are \(-2\), so it has \(4^r+1-2(-2)^r\) points over \(\mathbb F_{4^r}\). The same nine boundary points must be subtracted at every extension. Divide by 9 and then by 2. This is the point-count form of the [finite-field Fermat calculation](https://math.ucr.edu/~res/math205B-2021/app2number-theory/weil-conjectures1949.pdf).

## Quantitative high-degree subspaces for every fixed q,m

Write \(Q=q^{mr}\), \(h=(q^m-1)/(q-1)\). If \(W\) is an \(s\)-dimensional \(\mathbb F_q\)-subspace with \(W\setminus0\subset H\), the exact extension condition on \(w\) is \(w+u\in H\) for every \(u\in W\). It implies that \(w\notin W\) and that \(\langle W,w\rangle\setminus0\subset H\), since \(\mathbb F_q^\times\subset H\).

For \(n=q^s\) distinct translates, character expansion gives a uniform count
\[
 \#\{w:w+W\subset H\} = Qh^{-n}+O(n\sqrt Q+n).
\]
Indeed expand each subgroup indicator as the average of the \(h\) powers of a character of order \(h\), first off the \(n\) zero arguments. Except for the trivial tuple, the product is the character of a polynomial with at least one root multiplicity not divisible by \(h\); use the [Weil multiplicative character bound](https://doi.org/10.1073/pnas.34.5.204) in terms of the number of distinct roots. The \(h^n\) terms have total averaging weight 1 and removing zero arguments adds at most \(n\). If \(h=1\) the statement is immediate.

Consequently for fixed dimension \(s\), as \(r\to\infty\) at fixed \(q,m\) the number of full vector-dimension \(s\) subspaces through 1 is asymptotic to
\[
 \frac{Q^{s-1}}{ h^{\,\sum_{i=1}^{s-1}q^i}\prod_{i=1}^{s-1}(q^s-q^i)}.
\]
Multiply the uniform extension counts along an ordered basis beginning with 1 and divide by the number of those bases in one \(s\)-space. The same asymptotic holds for varying \(s\) whenever \(s q^{s-1}h^{q^{s-1}}/\sqrt Q\to0\). In particular full subspace dimensions grow at least \(\log_q r-O_{q,m}(1)\) for \(h>1\), even along high powers of a prime dividing \(m\) where the low-degree subfield explanation would predict none. All of this coexists with the same sharp integral denominator \(q\).
