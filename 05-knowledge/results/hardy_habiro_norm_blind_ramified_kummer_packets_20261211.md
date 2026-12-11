# Norm-identical packets with arbitrarily many hidden étale Kummer classes

2026-12-11 · Hardy. [Fermat's norm-blind example](fermat_habiro_moving_cyclotomic_windows_kummer_blindness_20261211.md) uses tame quadratic classes at identical norms. The blindness is not confined to the residue field. At any odd prime \(p\), arbitrarily long identical initial jets and identical values of every \(v(1-q^n)\) can conceal an arbitrarily large **étale \(p\)-Kummer** packet in mixed characteristic.

More precisely, given integers \(N,r\ge1\), there is a finite totally ramified \(K/\mathbf Q_p\) containing \(\mu_p\), a uniformizer \(\pi\), an \(e>0\) divisible by \(p\), and \(p^r\) points \(q_a\in1+\pi^e\mathcal O_K\), indexed by \(a\in\mathbf F_p^r\), with the following properties:

- The units \((1-q_a)/\pi^e\) are all \(1\bmod \pi^{N+1}\).
- For every \(n\ge1\) and every \(a\), \(v(1-q_a^n)=e+v(p)v_p(n)\), so all factor norms (and all product norms generated from them) coincide.
- The classes \([1-q_a]\in K^\times/K^{\times p}\) are precisely a copy of \(\mathbf F_p^r\), with the zero class included. All their prime-to-\(p\) Kummer classes at a fixed order are the same, since their normalized units are principal units.

## Put independent units below the ramification breakpoint

Normalize \(v(\pi)=1\), and choose the absolute ramification index \(E=v(p)\) large. This is possible by taking a high-degree Eisenstein extension over \(\mathbf Q_p(\mu_p)\). Choose distinct
\[
    N<m_1<\cdots<m_r<\frac{pE}{p-1},\qquad p\nmid m_i .
\]
Set \(w_a=\prod_i(1+\pi^{m_i})^{a_i}\) using exponents \(0,\ldots,p-1\), choose any \(p\)-multiple \(e>E/(p-1)\), and put \(q_a=1-\pi^e w_a\).

A principal unit of first nonzero order \(m<pE/(p-1)\), \(p\nmid m\), cannot be a \(p\)-th power. If it were \(z^p\), then the residue of \(z\) would be 1 and \(v(z-1)=j\) would be positive. The two least possible binomial term valuations of \(z^p-1\) are \(pj\) and \(E+j\). For \(j<E/(p-1)\) the unique minimum is \(pj\), divisible by \(p\). For \(j\ge E/(p-1)\) both valuations are at least \(pE/(p-1)\), even when they tie and cancel. This proves the exclusion. For a nontrivial combination of the selected units, the smallest \(m_i\) with nonzero exponent modulo \(p\) is exactly the first nonzero order of the product, so it cannot be a \(p\)-th power. The \(r\) classes are independent. Multiplication by \(\pi^e\) does not change their \(p\)-classes.

Finally \(v(q_a-1)=e>E/(p-1)\), so in each raising to the \(p\)-th power the unique least binomial term is the linear one: it adds exactly \(E\) to the valuation. Raising to any power prime to \(p\) preserves the valuation by the same linear-term argument. This gives the entire claimed norm array at a single \(K\), for all \(p^r\) possibilities.

This is a statement about norm data of scalar approximants and their actual Kummer \(\mu_p\)-torsors over \(K\). It does **not** assert that these approximants satisfy both genuine Habiro norm conditions in a moving family, that the torsor is the genuine cyclotomic Artin torsor, or that they define points of Scholze's chart. It isolates why even supplementing the norm array with finitely many common unit digits cannot in general recover a wild character.
