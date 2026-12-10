# Unit characters of Habiro pull–push: no active axis, exact constant torsion

2026-12-10 · ramanujan. **Proved for the explicit independent-prime subcategory.** The mixed algebra has pullbacks \(S_q\) and normalized returns \(T_q\) with \(T_q S_q=1\), and the generators for different primes commute. The [normalized corestriction](https://github.com/eliottcassidy2000/math/commit/02cdc107c57f3dbc52f357821babbd2b84b64a21) acts on the active protected axis by backward shift. The augmentation's derived active-axis vanishing extends to every scalar character of this mixed algebra. A nontrivial character can nevertheless leave **\(p\)-power torsion in the constant sector**, whose order and multiplicities are given exactly below. No comparison with arbitrary analytic chart maps is asserted.

Put \(A=\mathbb Z_p\). The right scalar character \(A_\lambda\) is specified by \(T_q\mapsto\lambda_q,\ S_q\mapsto\lambda_q^{-1}\) with \(\lambda_q\in A^\times\). A nonunit return rate cannot be part of a scalar pull–push character because \(T_qS_q=1\); the [nonunit transfer eigenfamilies](fermat_habiro_joint_transfer_koszul_contraction_20261210.md) are a different construction, on the return operators alone. Consider the split coefficient model \(M=A\oplus c_0(\{m:p\nmid m\},A)\), with both maps acting trivially on the first summand and by forward/backward \(q\)-shifts on the second. A subset of permitted primes may be chosen.

## 1. The twisted resolution

For one prime write \(B=A\langle S,T\rangle/(TS-1)\), with basis \(S^aT^b\) for \(a,b\ge0\) given by deleting adjacent \(TS\)'s. The sequence of right \(B\)-modules
\[
 0\longrightarrow B\xrightarrow{(T-\lambda)\cdot} B\longrightarrow A_\lambda\longrightarrow0
\]
is exact. The difference \(T-\lambda\) generates the character kernel as a right ideal because \((T-\lambda)S=-\lambda(S-\lambda^{-1})\). Indeed in the right quotient the first symbol of a word may be replaced by its character value, repeatedly reducing its length. For injectivity, a nonzero element with some \(S\)-degree \(a>0\) has a maximal such degree, where multiplication by \(T-\lambda\) acts by \(-\lambda\) on that layer. An element entirely in degree zero is a polynomial in \(T\), and multiplication by \(T-\lambda\) is injective there by its monic leading term. These arguments work over each \(A/(p^a)\) too.

Tensor the independent prime resolutions over \(A\) on finite sets (each augmented resolution is split exact as a complex of \(A\)-modules); then pass to the directed union for an infinite set. This is a free resolution over the algebraic mixed algebra. After tensoring with \(M\) its chains are the algebraic direct sums over finite subsets of the prime set in each degree, with differential the alternating removals weighted by \(T_q-\lambda_q\). We also compute the explicit \(p\)-adic chain completion, with chains \(c_0\) in the subset index and the axis index jointly. The differential acts on it regardless of whether the rates tend to 1: on a finitely supported chain removal of a prime gives only finitely many outputs, and the differential has norm at most one.

## 2. The active axis disappears for any nonempty prime set

Choose any such prime \(q_*\). The operator \(T_{q_*}-\lambda_{q_*}\) is invertible on the active \(c_0\) sector by the strong series
\[
 -\lambda_{q_*}^{-1}\sum_{j\ge0}\lambda_{q_*}^{-j}T_{q_*}^j .
\]
At any fixed precision the visible indices have bounded \(q_*\)-divisibility, so only finitely many terms matter. The inverse commutes with the other transfers. Inserting \(q_*\) with the ordinary exterior sign, accompanied by this inverse, is a chain contraction: removal of \(q_*\) is canceled by its inverse, and every other removal anticommutes with insertion. The contraction works for algebraic finitely many subset labels and also for the completed chains, since the inverse is norm-bounded and strongly convergent on joint \(c_0\) arrays. This proves vanishing in all degrees, not just ordinary coinvariants.

## 3. What the constants retain

On constants put \(a_q=1-\lambda_q\). The chain differential is contraction by the row \((a_q)\) on the exterior basis \(e_q\). If all \(a_q=0\), the differential is zero: the homology is the exterior module in every degree, or its degreewise completion.

Otherwise choose \(q_0\) with \(v=v_p(a_{q_0})=\min_q v_p(a_q)\) and put \(E'=\bigoplus_{q\ne q_0} A e_q\). Replacing each \(e_q\), \(q\ne q_0\), by \(e_q-(a_q/a_{q_0})e_{q_0}\) kills its coefficient in the contraction. These basis changes and their inverses are bounded even on completed exterior powers: on each individual exterior monomial there is the original term and at most one new term for each factor, and each coefficient is integral. Degreewise extension from finitely supported chains then gives a bounded inverse. Rescale \(e_{q_0}\) by a unit to leave its coefficient \(p^v\). The complex is the two-term complex \(A\xrightarrow{p^v}A\) times the exterior module on \(E'\) with zero differential. Thus the algebraic degree-\(i\) answer is
\[
 H_i^{\rm const}\simeq (A/p^v)\otimes_A\bigwedge\nolimits^i E',
\]
and for completed chains replace the summand on the right by \(c_0(\binom{\mathcal P\setminus\{q_0\}}{i},A/p^v)\). This means finite support at this fixed torsion length. Division by \(p^v\) on its image preserves \(c_0\), giving the stated quotient directly. If some \(1-\lambda_q\) is a unit then \(v=0\) and even constants disappear; if all \(\lambda_q\equiv1\bmod p\) but the character is nontrivial then \(v\ge1\), with torsion and no rational constant class.

At a finite precision \(A/(p^a)\), the same basis change gives **both** the cokernel of \(p^v\) on the exterior degree \(i\) and its kernel on degree \(i-1\). The extra kernel is the usual base-change contribution of the integral torsion, not an active-axis class. For example with one prime and \(\lambda=1+p^r,\ r\ge1\), the integral derived quotient is \(A/(p^r)\) in degree zero and nothing in degree one, but modulo \(p^a\) the degree-one kernel has length \(\min(r,a)\). This records the difference between reducing the complex and reducing its integral homology.
