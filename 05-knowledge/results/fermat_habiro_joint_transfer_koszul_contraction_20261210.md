# The completed joint Habiro transfer equations have no higher obstruction

2026-12-10 · ramanujan. **Proved for the coefficient model on the protected axis.** The [normalized corestriction](https://github.com/eliottcassidy2000/math/commit/02cdc107c57f3dbc52f357821babbd2b84b64a21) acts there by selection and division of the index; in the notation \(n=(p-1)m\), a permitted prime degree \(q\ne p\) acts on coefficients by \(T_qf(m)=f(mq)\), where \(p\nmid m\). The one-prime and joint eigenfamilies become the degree-zero case of an explicit contraction. Compatible inhomogeneous equations at all those primes have a common solution with no loss of \(p\)-adic precision. This is a statement on the explicit axis, not the actual analytic Habiro chart or a comparison of either chart's cohomology.

Let \(\mathcal M=\{m\ge1:p\nmid m\}\), let \(\mathcal P\) be any set of permitted primes, and let \((\lambda_q)\) be a family in \(\mathbb Z_p\) tending to zero across \(\mathcal P\) (only finitely many are nonzero modulo each \(p^a\)). Define \(C^j\) to be \(c_0(\mathcal M\times\binom{\mathcal P}{j},\mathbb Z_p)\): modulo each \(p^a\), only finitely many pairs \((m,I)\) have a nonzero entry. Order the primes increasingly and put
\[
 (df)_J(m)=\sum_{q\in J}(-1)^{\operatorname{pos}(q,J)-1}(T_q-\lambda_q)f_{J\setminus\{q\}}(m).
\]
The operators commute, so \(d^2=0\). It acts on the stated \(c_0\) space: on a finitely supported array the shift part can extend \(I\) only by a prime dividing one of the finitely many supported input indices \(m\); the scalar part extends by only finitely many primes at each precision. The differential has norm at most one.

**Result.** If every \(\lambda_q\) lies in \(p\mathbb Z_p\), all positive-degree cohomology vanishes by an integral contraction. The degree-zero cohomology is isometrically \(c_0(\mathcal M_{\rm blocked},\mathbb Z_p)\), where \(\mathcal M_{\rm blocked}\) consists of the indices not divisible by any prime in \(\mathcal P\). If at least one \(\lambda_q\) is a unit, the entire complex is contractible, including degree zero. All formulas work modulo \(p^a\) on finitely supported arrays and commute with reduction.

## 1. Remove every nonunit rate at once

Write \(m=r\prod_q q^{e_q}\) with \(r\) blocked. Apply the following transform to each cochain label \(I\):
\[
 (W_\lambda f)_I(m)=
 \sum_{0\le j_q\le e_q}
 \left(\prod_{q:e_q>0}\binom{e_q}{j_q}\lambda_q^{e_q-j_q}\right)
 f_I\!\left(r\prod_q q^{j_q}\right).
\]
Only finitely many coordinates occur in a row, with a factor with exponent zero interpreted as 1. The transform and its inverse \(W_{-\lambda}\) have norm at most one. The inverse identity follows from the binomial identity in each coordinate or \(W_\lambda W_\mu=W_{\lambda+\mu}\). For a single input delta and a fixed precision, the new index can exceed the original valuations only at one of finitely many primes with \(\lambda_q\not\equiv0\bmod p^a\), and then by fewer than \(a\) extra powers at each increased prime. This proves that both transforms preserve the joint \(c_0\) condition, by sup-norm approximation by finite arrays. In particular they are isometries.

Pascal's identity in the \(q\)-coordinate gives
\[
 (T_q-\lambda_q)W_\lambda=W_\lambda T_q.
\]
Indeed increasing \(e_q\) by one splits its binomial coefficient into the old coefficient with the input index shifted by one and the old coefficient multiplied by \(\lambda_q\). The same \(W_\lambda\) therefore identifies the entire transfer complex with the zero-rate complex. On degree zero, a delta at blocked \(r\) transforms into the Euler-product eigenfamily \(f(r\prod q^{e_q})=\prod\lambda_q^{e_q}\); general blocked families follow by linearity and continuity.

## 2. Contract the zero-rate complex at a conserved index

For a coordinate \((m,I)\), define its label \(b=m\prod_{q\in I}q\). The zero-rate differential keeps \(b\) unchanged: the term at \(J\) for \(q\in J\) reads the coefficient \((mq,J\setminus\{q\})\). At fixed \(b\), the coordinates are exactly the subsets of the finite set \(S_b=\{q\in\mathcal P:q\mid b\}\), since \(m=b/\prod_{q\in I}q\) is then forced. The differential is the alternating subset differential including the empty subset in degree zero.

If \(S_b\ne\varnothing\), put \(q_0=\min S_b\). Contract by taking the coefficient at \(I\cup\{q_0\}\) when \(q_0\notin I\), and zero when \(q_0\in I\), with the input integer index divided by \(q_0\) in the first case to preserve \(b\). There is no contraction sign because \(q_0\) is first in the fiber ordering. If \(q_0\notin I\), the term deleting \(q_0\) in \(hd\) gives the original coefficient and the other terms cancel \(dh\). If \(q_0\in I\), the term deleting \(q_0\) in \(dh\) gives the original coefficient and all other terms vanish. For \(S_b=\varnothing\) there is just the degree-zero coordinate. Thus \(dh+hd=1-\Pi_{\rm blocked}\). This is a joint \(c_0\) contraction: each output reads at most one input coefficient, and a changed input can affect at most one output since \(q_0\) is determined by its conserved label. Conjugating by \(W_\lambda\) gives the nonunit-rate contraction.

In particular suppose \(g=(g_q)\) is in the joint \(c_0\) space and
\[
 (T_q-\lambda_q)g_s=(T_s-\lambda_s)g_q
\]
for all \(q,s\). Then \(f=W_\lambda hW_{-\lambda}g\) is the unique solution of \((T_q-\lambda_q)f=g_q\) with all blocked coefficients zero, and \(\|f\|\le\|g\|\). The normalization is unchanged by \(W_\lambda\) at blocked indices.

## 3. A unit rate kills the whole complex

For a fixed unit rate \(\lambda_{q_*}\), \(T_{q_*}-\lambda_{q_*}\) has the integral inverse \(-\lambda_{q_*}^{-1}\sum_{a\ge0}\lambda_{q_*}^{-a}T_{q_*}^a\). This is a strong, not operator-norm, convergence statement: on each \(c_0\) array and at each fixed precision, the finitely many visible indices have bounded \(q_*\)-divisibility. It applies in every cochain degree and the inverse commutes with the other transfer operators. Compose it with contraction at \(q_*\) on the subset labels, using the sign of its insertion in increasing order. The usual one-coordinate cancellation is \(dh+hd=1\): the \(q_*\) differential term is undone by the inverse, and the other terms occur with opposite signs. Hence nothing survives, even in degree zero.

The null-family hypothesis matters before one asks about cohomology: if infinitely many \(\lambda_q\) remain nonzero at some precision, applying \(d\) to a blocked delta produces infinitely many visible prime coordinates at that precision. The displayed differential then does not act on this restricted joint complex in the first place.
