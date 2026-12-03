# A solvable trace quintic and its order-five Hecke character

Let \(D_0=2,D_1=X,D_{n+1}=XD_n-D_{n-1}\). The identity \(D_n(z+z^{-1})=z^n+z^{-n}\) gives \(D_m\circ D_n=D_{mn}\). Thus the same objects admit a recurrence using adjacent indices and a composition law using products of indices. The even Lucas traces of the golden unit are \(D_k(3)=L_{2k}\), beginning with 3, 7, 18 and 47. We use the fifth inverse of the trace parameter 3. Solvability here is a property of this particular polynomial. The De Moivre quintic family already has a classical radicals formula. [Spearman and Williams](https://people.math.carleton.ca/~williams/papers/pdf/222.pdf)

## The five labels and their symmetries

**PROVED.** Put \(f=D_5(X)-3=X^5-5X^3+5X-3\), \(K=\mathbb Q(\zeta_5)\), \(u=(\varphi^2)^{1/5}>1\), and \(E=\mathbb Q(\theta)\), where \(\theta=u+u^{-1}\). The five roots are
\[
 \theta_j=\zeta_5^j u+\zeta_5^{-j}u^{-1},\qquad j\in\mathbb F_5.
\]
They are distinct since two nonzero numbers have the same sum with their inverses precisely when they agree or multiply to one. The polynomial \(f(X+3)\) is Eisenstein at 5, with constant term 120. The field \(M=K(u)\) has degree at most 20. It contains both \(K\) and the degree-five field \(E\), so its degree is exactly 20. It is normal since each conjugate of \(u\) has the form \(\zeta_5^b u^{\pm1}\).

If an automorphism sends \(\zeta_5\) to \(\zeta_5^a\), it sends \(\varphi^2\) to \(\varphi^{2\epsilon}\), with \(\epsilon=(a\mid5)\). On the labels the action is affine, \(j\mapsto\epsilon(aj+b)\). The multiplier \(a\epsilon=a^3\) permutes \(\mathbb F_5^\times\) as \(a\) varies. The action is faithful and the group is the full \(C_5\rtimes C_4=\mathrm{AGL}_1(5)\). Thus \(M\) is also the splitting field. This is the normalizer in \(S_5\) of the translation five-cycle. Its derived subgroup is the translations.

There are exactly four tournaments on these labels invariant under all translations. Choose one winning difference from each of \(\{1,-1\}\) and \(\{2,-2\}\). The four choices form a free orbit of the multiplier group, and multiplication by −1 reverses all arcs. Preserving a *single* choice restricts the affine group to the translations. Keeping the four choices alone loses the translation, as the primes 11 and 211 illustrate below. The permutation on the five labeled points retains both pieces.

The auxiliary generator \(v=\varphi^{1/5}-\varphi^{-1/5}\) satisfies \(v^5+5v^3+5v=1\), and \(v^2+2=\theta\). Thus the normalized defining polynomial tabulated by the LMFDB gives the very same field. [Field 5.1.78125.1](https://www.lmfdb.org/NumberField/5.1.78125.1)

## Which integer color preserves the quintic?

**PROVED for every positive k.** For the new radical \(u^k\), applying \(D_k\) to the five roots sends label \(j\) to \(kj\bmod5\). The equation for the new parameter is \(D_5(X)=L_{2k}\).

* If \(5\nmid k\), the images are five distinct conjugates. Thus \(\theta[k]=D_k(\theta)\) generates \(E\), and all five roots generate the same splitting field \(M\).
* If \(5\mid k\), all old conjugates map to the common integer \(L_{2k/5}\). To recover the other roots of the *new equation*, use \(\zeta_5^j u^k+\zeta_5^{-j}u^{-k}\) for the four nonzero labels. They belong to \(K\), where the multiplier action on them is transitive and faithful. The equation factors into one linear factor and one irreducible quartic with splitting field \(K\).

Hence the index 15 collapses the five labels to the value 18. The indices 112 and 113 transport them by the inverse permutations \(j\mapsto2j\) and \(j\mapsto3j\). Their product restores the original relative labeling. The trace parameters themselves generally change under composition. At indices 8 and 9 all labels survive, with multipliers 3 and 4.

**The integral information in a surviving color.** Direct resultants give \(\operatorname{disc}(D_5(X)-t)=5^5(t^2-4)^2\). Indeed the derivative has four simple critical points, with critical values 2 and −2 each twice. Hence \(\operatorname{disc}(f)=5^7\). The Eisenstein generator \(\theta-3\) is a local uniformizer in the totally ramified degree-five extension at 5. Its first five powers form a local integral basis since their valuations have distinct residues modulo 5. Other primes cannot divide the power-order index, so \(\mathcal O_E=\mathbb Z[\theta]\). Since \(L_{2k}^2-4=5F_{2k}^2\), for all \(5\nmid k\) one obtains
\[
 [\mathcal O_E:\mathbb Z[\theta[k]]]=F_{2k}^2 .
\]
At the first doubling, \(\eta=\theta^2-2\) has trace parameter 7 and \(3\theta=(\eta+2)(\eta^2-\eta-1)\). The new order has index 9. Modulo 3 its polynomial is \((X-1)(X^2-X-1)^2\), even though the field is unramified at 3. At the next doubling the index is \(F_8^2=21^2\) and 7 enters as well.

For the primes 2, 3, 5, 7, 113 the first positive Fibonacci zero indices are respectively 3, 4, 5, 8, 19. These indices divide exactly the later zero indices, by the Fibonacci addition identity or the first return of the Fibonacci matrix to a scalar. Thus the generator at \(k=112\) has index divisible by 3 and 7, and its index is coprime to 2, 5 and 113. At \(k=113\) the index is coprime to all five tracked primes. Every repeated trace doubling preserves the field, and the doubling indices can acquire 3 and 7 while always avoiding 2, 5 and 113.

## A multiplicative recursion with values at the three integers

**PROVED.** For every unramified prime \(p\), Frobenius has multiplier \(p^3\bmod 5\). Whenever the multiplier differs from 1, translation of the origin makes the affine map a pure multiplication, since it has exactly one fixed point.

| Rational prime | Cycle lengths on five labels | Local denominator of the Dedekind zeta function of E, with \(X=p^{-s}\) |
|---|---|---|
| \(p\equiv2,3\pmod5\) | 1,4 | \((1-X)(1-X^4)\) |
| \(p\equiv4\pmod5\) | 1,2,2 | \((1-X)(1-X^2)^2\) |
| \(p\equiv1\pmod5\), zero translation | 1,1,1,1,1 | \((1-X)^5\) |
| \(p\equiv1\pmod5\), nonzero translation | 5 | \(1-X^5\) |
| \(p=5\), totally ramified | one residue-degree-one prime | \(1-X\) |

At 11 the polynomial is irreducible and at 211 it splits completely, although these two primes have identical multipliers. At 2, 3, 7, 113 the single linear roots of \(f\) are respectively 1, 0, 4 and 66. All four primes have cycle type 1,4.

Write \(b(n)\) for the number of integral ideals of \(E\) of norm \(n\). Compute the local coefficients by multiplying one geometric series per prime ideal over \(p\), then multiply across the prime-power factors of \(n\). For cycle type 1,4 one gets \(b(p^r)=1+\lfloor r/4\rfloor\). For the ramified prime, \(b(5^r)=1\). Consequently
\[
 (b(15),b(112),b(113))=(1,2,1),\qquad b(8)=b(9)=1.
\]
Both ideals of norm 112 contain the unique prime of norm 7. One contains the fourth power of the norm-2 prime and the other contains the prime of norm 16. This choice survives with the same integer norm. The equality at Catalan's neighboring values 8 and 9 terminates at the scalar count. Their rational-prime supports and prime-power states differ.

**The tracked primes are norms of explicit elements.** Put \(a=\theta-1\) and \(e=\theta^2-2\). Then
\[
 N(a)=2,\qquad N(\theta)=3,\qquad N(\theta+2)=5,\qquad N(e)=7.
\]
The first, second and third evaluations follow from the defining polynomial of \(\theta\). The fourth uses the constant term in the degree-five polynomial of \(e\). Thus \(\theta(\theta+2)\) generates the ideal of norm 15. The two ideals of norm 112 are generated by \(a^4e\) and \((2/a)e\). The integer \(2/a\) generates the separate quartic prime over 2 because \((2)\) is the product of the two unramified primes and \((a)\) is the linear prime.

## Why precisely 23 and 113 appear in the fourth-root test

**PROVED.** Ask for residue characteristics in which the golden quintic root can also be a fourth root of the first tracked prime, 2. The exact resultant is
\[
 \operatorname{Res}_X(f(X),X^4-2)=N_E(\theta^4-2)=2599=23\cdot113.
\]
For a short integral check reduce \(f\) modulo \(X^4-2\) to \(-5X^3+7X-3\). Multiplication by this remainder on the basis \(1,X,X^2,X^3\) has matrix with rows \((-3,-10,0,14),(7,-3,-10,0),(0,7,-3,-10),(-5,0,7,-3)\), of determinant 2599. Thus these two primes are exactly the possible characteristics even when roots in algebraic closures are allowed. Their actual common roots over the prime field are respectively 8 and 66. Explicitly \(\theta^4-2\) factors in \(\mathcal O_E\) as
\[
 (2\theta^3+\theta^2-4\theta+2)\,(2\theta^4-9\theta^2-2\theta+8).
\]
The respective norms are 23 and 113, so the second factor generates the unique norm-113 ideal.

At that prime \(\bar\theta=66\) has order 112: \(66^{56}=-1\) and \(66^{16}=16\) modulo 113. The fourth-root relation gives
\[
  \bar\theta^{28}=2^7=15\pmod{113}.
\]
Consequently the order-four subgroup defining the [archived 113-site Gaussian graph](../triple_15_112_113_20261201/LEE.md) is exactly \(\langle\bar\theta^{28}\rangle=\{1,-1,15,-15\}\). Multiplication by the residue of \(\theta\) permutes all 28 graph factors in one cycle. At 23 the common root 8 instead has order 11. The resultant selects both earlier tournament target primes, while the order-four graph construction uses the 113 branch.

## An actual order-five Hecke L-function

**PROVED using Artin reciprocity, induction and the conductor–discriminant formula.** Write \(N=\operatorname{Gal}(M/K)=C_5\). For any nontrivial complex character \(\psi\) of \(N\), the four-dimensional augmentation representation of the five-label permutation action is \(\operatorname{Ind}_N^G\psi\). On restriction to translations its four Fourier characters are the distinct nontrivial characters, and the multiplier group permutes them transitively. Inducing from one of these character lines gives exactly that representation. Consequently the identity of uncompleted L-functions is
\[
 \frac{\zeta_E(s)}{\zeta(s)}=L_K(s,\psi).
\]
Here \(\psi\) on the right is the finite-order unitary Hecke character corresponding by class field theory to the cyclic degree-five extension \(M/K\). The equality holds first in the convergent half-plane and then by analytic continuation. At 5 the two Dedekind local factors cancel and the primitive Hecke factor is 1. For the unramified type 1,4 the quotient factor is \((1-X^4)^{-1}\). Hence the Dirichlet coefficients of the quotient at 15, 112 and 113 all vanish, while the full ideal counts distinguish the middle input. [Artin on induction](https://doi.org/10.1007/BF02941010) · [Artin on discriminants](https://doi.org/10.1515/crll.1931.164.1) · [LMFDB Artin representation](https://www.lmfdb.org/ArtinRepresentation/4.78125.5t3.a.a)

In detail, the augmentation representation has Artin conductor \(|\operatorname{disc}E|=5^7\). Its description by induction gives conductor \(|\operatorname{disc}K|N_{K/\mathbb Q}(\mathfrak f_\psi)=5^3 N_{K/\mathbb Q}(\mathfrak f_\psi)\). Thus \(\mathfrak f_\psi=\mathfrak p^4=(5)\), since the unique prime of \(K\) above 5 has norm 5. The extension \(M/K\) is the entire ray class field of this modulus. To see the last assertion, the Minkowski bound for \(K\) is less than 2, so the ray group is the unit group of \(\mathcal O_K/(5)\) modulo global units. The former has order 500. Modulo 5 write \(h=\zeta_5-1\) with \(h^4=0\). The reductions of \(\zeta_5=1+h\) and \(\varphi=1+\zeta_5+\zeta_5^{-1}=3+h^2-h^3\) have respective orders 5 and 20 and generate subgroups with trivial intersection, by the linear coefficient of \(h\). The ray group therefore has order at most 5. It surjects onto \(N\), so its order is exactly 5. This identifies all four nontrivial characters with the four Galois-conjugate realizations of the displayed L-function. The proof specifies this quartic base and character conductor.

## What transports to an arbitrary number field

**PROVED by restriction and induction.** Given any number field \(B\), form the finite étale algebras \(E\otimes_{\mathbb Q} B\) and \(K\otimes_{\mathbb Q}B=\prod_i K_i\). Define the zeta function of a product by multiplying the zeta functions of its fields. Each \(K_i\) has a specified embedding of \(K\) from the tensor construction. Restricting the five-root permutation representation to the absolute Galois group of \(B\) restricts its augmentation as well. The double-coset formula for the induced character then gives
\[
 \frac{\zeta_{E\otimes B}(s)}{\zeta_B(s)}
   =\prod_i L_{K_i}(s,\psi\circ N_{K_i/K}).
\]
Each norm uses the indicated embedding on that component. On the right the character may acquire order one after base change. For example \(B=K\) recovers the four nontrivial characters of \(M/K\), and \(B=M\) gives \(\zeta_M^4\) on both sides.

**An explicit order-five character on every base.** If the base \(B\) is prescribed and one wants the character to have exact order five *over that base itself*, set \(c=5|\operatorname{disc}B|\) and take any prime \(\ell\mid c^4+c^3+c^2+c+1\). It is coprime to \(5\operatorname{disc}B\). The residue of \(c\) has exact order five modulo \(\ell\), since a common prime divisor of the displayed polynomial and \(c-1\) must divide 5. Hence \(\ell\equiv1\pmod5\). The unique cyclic quintic subfield \(J\subseteq\mathbb Q(\zeta_\ell)\) is totally ramified at \(\ell\), where \(B\) is unramified. Thus \(J\cap B=\mathbb Q\) and \(BJ/B\) is cyclic of order five. Take any order-five Dirichlet character cutting out \(J\) and compose with the idele norm \(N_{B/\mathbb Q}\). Reciprocity gives one of the four exact order-five unitary Hecke characters of \(BJ/B\).

The cyclic group acts on five sites by translations and preserves the tournament of winning differences 1 and 2. Its four nonconstant Fourier lines retain the four individual character weights. For a Frobenius step \(b\), these weights are \(\zeta_5^{jb}\) for \(j=1,2,3,4\). The full permutation sees only fixed points or a five-cycle. Retaining the selected Fourier line recovers the local Euler factor of the individual character; at ramified places the inertia-fixed subspace gives the Artin factor. This produces a finite-order character family for arbitrary base fields. Infinite-order unitary Hecke characters require additional local data.

**Reproduction.** Run `gp -q -f quintic.gp` in this directory. It checks both generators, the irreducible and split primes, global discriminants, the Fibonacci index formulas at selected inputs, the ray group, and the three norm counts against PARI's independent ideal enumeration.
