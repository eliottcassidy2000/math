# Exact inertia left out by incomplete CM torsion towers

2026-12-10 · riemann. Over an imaginary quadratic field, keeping all torsion of an abelian variety with abelian torsion field gives the whole abelian extension. What is lost upon keeping only some rational-primary torsion is also exact: it is a subgroup of the omitted **unit** inertia, and the only correction comes from finitely many conductor characters. This is an infinite-level complement to the [finite ray readout on the connected CM construction](https://github.com/eliottcassidy2000/math/commit/b6639f7b611c8ae5374b3a4492f51c773124ca09).

Let \(A/K\) be positive-dimensional with \(K(A_{\rm tors})/K\) abelian, \(K\) imaginary quadratic. For a nonempty set \(S\) of rational primes let \(L_S=K(A[\ell^\infty]:\ell\in S)\), and let \(K_S^{\rm ab}\) denote the maximal abelian extension of \(K\) unramified at every finite place not above \(S\). Write
\[
U_{\overline S}=\prod_{v\nmid S}\mathcal O_{K,v}^{\times},
\]
embedded in the finite ideles with coordinate \(1\) at all places above \(S\). Take one oriented type-\((1,0)\) Hecke character \(\psi_i\) for each full coefficient orbit of the Tate representations, with its finite-idèle convention \(\psi_i(a)=a\) for principal \(a\in K^\times\). Then Artin reciprocity identifies
\[
\operatorname{Gal}(K^{\rm ab}/L_S)
\ \cong\
\{u\in U_{\overline S}: \psi_i(u)=1\text{ for every }i\}.
\]
In particular \(L_S\) contains \(K_S^{\rm ab}\), and \(L_S/K_S^{\rm ab}\) is finite with exact Galois group the image of \(U_{\overline S}\) under the tuple of finite unit characters \((\psi_i)_i\). If \(S\) contains the rational primes below all their conductors, then \(L_S=K_S^{\rm ab}\). This also permits infinite omitted sets or a single retained rational prime.

## Proof

By Faltings semisimplicity an abelian Tate representation splits over an algebraic closure of its coefficient field as characters. The [algebraic Hecke character correspondence](https://math.stanford.edu/~conrad/DarmonCM/2011Notes/algebraic%20Hecke%20characters.pdf) applies to these geometric abelian characters. At the two embeddings the weights are each 0 or 1 and add to 1 by weight-one purity, so each character can be oriented to type \((1,0)\) by choosing its conjugate if necessary. On a principal ray its values contain a full nonzero ideal's worth of differences of elements of \(K\), so its value field \(T_i\) contains \(K\). Rationality of Frobenius polynomials, Chebotarev and semisimplicity keep its whole coefficient orbit, with multiplicities. The same Hecke characters give the compatible representations at every rational prime: their avatars match the Frobenius traces of one Tate representation, hence they match the same rational traces at every other prime and semisimplicity gives equality there.

The resulting whole orbit over any rational \(\ell\) tests the identity precisely by
\[
\psi_i(x)\otimes1=x_\ell\qquad\text{inside }T_i\otimes_{\mathbf Q}\mathbf Q_\ell ,
\]
where \(x_\ell\in(K\otimes\mathbf Q_\ell)^\times\) is the tuple of local components. This is the finite-idèle avatar with the factor \(x_\ell^{-1}\) in the oriented type. The other coefficient embeddings in the orbit test the conjugates of the same equation; none may be dropped when using a fixed rational \(\ell\).

If an idele \(x\) represents a Galois element fixing \(L_S\), choose one retained \(\ell\) and one orbit \(i\). The identity there implies \(a=\psi_i(x)\in K\): the inclusion \(K\subseteq T_i\) remains injective on the quotient vector space after extension to \(\mathbf Q_\ell\), so membership in the smaller space is detected. For every retained \(\ell'\) the same equation gives \(x_{\ell'}=a\). Normalize by \(y=x/a\); it is \(1\) at every retained place and \(\psi_i(y)=1\). All other orbit characters also have \(\psi_j(y)=1\), by their equation at one retained prime, now with local tuple \(1\).

It remains to see that this normalized idele is a *unit* at every omitted place, not merely supported there. Let \(\mathfrak a\) be its fractional ideal of valuations. For the class number \(h_K\) choose \(b\in K^\times\) with \(\mathfrak a^{h_K}=(b)\). Thus \(y^{h_K}/b\) is an everywhere finite unit. An algebraic Hecke character on the product of finite unit groups has finite image (it factors through its conductor). Hence \(1=\psi_i(y)^{h_K}=b\,\psi_i(y^{h_K}/b)\) forces \(b\) to be a root of unity, and \(\mathfrak a^{h_K}\), hence \(\mathfrak a\), is trivial. So \(y\in U_{\overline S}\). It is unique: two normalized representatives differ by a principal idele equal to \(1\) at one retained completion, hence by \(1\).

Conversely every such unit \(y\) satisfies every retained avatar identity and fixes \(L_S\). This proves the kernel description. For an imaginary quadratic field the finite idèles modulo \(K^\times\) give the abelian Artin group; \(K^\times\) is closed here, since in the open finite-unit subgroup its intersection is the finite global unit group. The Artin image of \(U_{\overline S}\) is closed by compactness, and its fixed field is \(K_S^{\rm ab}\) by local reciprocity, since its factors are exactly the omitted inertia groups. Taking the quotient by the common kernel proves both the finite correction and its exact size. Taking all rational primes recovers the full-torsion result with no auxiliary norm-factor choice.

## Example: a correction of order four

For \(K=\mathbf Q(i)\) and \(E:y^2=x^3-x\), the coefficient field of the \(\mathcal O_K\)-linear Hecke character is \(K\). Its finite unit image lies in \(\mu_4\) and contains \(\mu_4\) by evaluating on the global units, so is exactly \(\mu_4\). It is supported at the unique place over \(2\): the model has good reduction away from \(2\), and comparing an avatar at a different residue characteristic makes this unramifiedness a statement about the finite Hecke conductor. Thus for any odd rational prime \(\ell\) the field \(K(E[\ell^\infty])\) contains the entire maximal abelian extension unramified away from places above \(\ell\), and has degree exactly four over it. Keeping both \(2\) and \(\ell\) instead gives exactly the maximal abelian extension unramified outside those two rational primes.
