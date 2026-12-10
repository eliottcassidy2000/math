# A one-character gate for the finite ghost-budget solver

[Shannon's exact weighted solver](https://github.com/eliottcassidy2000/math/commit/d35bfe280af64101977eed4f3954eda11e0ffd2a) tests residue arrays on \(\mathbb Z/D\), where \(D\) is the prime-to-\(p\) part of the lcm of the missing indices \(B\). For a return time \(d\) and a twist \(c\), the array is invariant under \(j\mapsto Q^d j+c\), and every missing pushforward \(j\mapsto bj\) has zero multiplicity in \(\mathbb F_p\). This note replaces the **unweighted feasibility search** for each \((d,c)\) by a norm and one scalar trace. The weight minimization is only needed for return types that pass.

Let \(Q=p^a\), choose \(\zeta\) primitive of order \(D\), and suppose \(\gcd(D,b)\nmid r\) for every \(b\in B\); otherwise no array is visible. Set
\[
K=\mathbb F_{Q^d},\quad
D'=D/\gcd(D,r),\quad
s=\operatorname{ord}_{D'}(p),\quad
F=\mathbb F_{p^s},\quad F_0=F\cap K.
\]
Let \(E\subseteq K\) be the subfield spanned over \(\mathbb F_Q\) by \(r\)-th powers in \(K\). Thus \(E\) is the field used in Shannon's intermediate trace. Choose \(z\) in an algebraic closure with \(z^{Q^d-1}=\zeta^c\) and put \(\delta=\zeta^{cr}\).

**Exact gate.** A visible array of any weight with return type \((d,c)\) exists if and only if both tests pass:
1. \(N_{F/F_0}(\delta)=1\).
2. For one nonzero solution \(x_0\in F\) of \(x_0=\delta x_0^{Q^d}\), set \(A_0=z^r x_0\in K\). Then
\[
\operatorname{Tr}_{K/F_0E}(A_0)\ne0 .
\]
The norm test is the integer condition \(D'\mid c(p^s-1)/(p^{[F_0:\mathbb F_p]}-1)\). The second test does not depend on the choices of the nonzero \(x_0\) or \(z\). A return type failing either test can be discarded before generating even one array. One that passes has a witness whose Fourier transform is zero outside the measured \(p\)-cyclotomic orbit.

## Fourier reduction and completeness

Use \(\widehat f(k)=\sum_{j\bmod D} f_j\zeta^{kj}\). The vanishing of the pushforward by \(b\) is equivalent to \(\widehat f(k)=0\) for \(k\) in the image of multiplication by \(b\) on \(\mathbb Z/D\): the Fourier coefficients of the pushforward are \(\widehat f(bk)\), and Fourier inversion is valid as \(p\nmid D\). This proves the initial condition on \(r\).

Because \(f_j\in\mathbb F_p\), \(\widehat f(pk)=\widehat f(k)^p\). Affine-return invariance is equivalent to
\[
\widehat f(k)=\zeta^{ck}\widehat f(Q^d k).
\]
Consequently at \(k=r\), the coefficient lies in \(F\) and solves \(x=\delta x^{Q^d}\). Conversely every solution produces an admissible array: set \(\widehat f(p^i r)=x^{p^i}\) on this orbit and define all other coefficients to be zero. The relation is compatible on this orbit by Frobenius, and all its indices are allowed by the missing constraints. Fourier inversion gives coefficients in \(\mathbb F_p\). In particular there is no extra array-shape obstruction at the feasibility stage.

The automorphism \(x\mapsto x^{Q^d}\) generates the cyclic Galois group of \(F/F_0\). Its fixed line after twisting by \(\delta\) is either zero or \(x_0F_0\). Existence of a nonzero solution is equivalent to the norm condition: the image of \(x\mapsto x/x^{Q^d}\) has size \((|F|-1)/(|F_0|-1)\) and lies in the norm kernel of that same size. The amplitude line is then exactly \(A_0F_0\). Each of its elements lies in \(K\) by the displayed fixed equation.

## The trace gate on the whole line

We need some \(x\in F_0\) for which \(\operatorname{Tr}_{K/E}(A_0x)\ne0\). By nondegeneracy of trace over \(E/\mathbb F_p\), failure for all \(x\) is equivalent to \(\operatorname{Tr}_{K/\mathbb F_p}(A_0xe)=0\) for all \(x\in F_0,e\in E\). The \(\mathbb F_p\)-span of their products is \(F_0E\): it is closed under products, is a finite domain containing 1 and the two fields, and hence is their compositum. Trace transitivity and nondegeneracy over that compositum prove test 2. Replacing \(x_0\) scales \(A_0\) by \(F_0^\times\); replacing \(z\) scales it by an \(r\)-th power in \(K\), contained in \(E^\times\). Neither changes the test. Once the tests pass, an \(x\) can be found by evaluating an \(\mathbb F_p\)-basis of \(F_0\), and a scalar \(\tau\in K^\times\) making the final absolute trace nonzero can be found as in the original solver.

For the trace-zero example over \(\mathbb F_2\) with \(D=5,r=3,d=2,c=0\), \(F=\mathbb F_{16}\), \(F_0=K=\mathbb F_4\), \(E=\mathbb F_2\). The whole return type is not obstructed even though the array on all four nonidentity fifth roots gives amplitude 1 and dies. Use the one inverse pair \(\{\zeta,\zeta^{-1}\}\) instead; its amplitude \(\zeta^3+\zeta^2\) has trace 1 to \(\mathbb F_2\). The two translated copies give a four-root witness. The gate distinguishes failure of one array from failure of an entire return type.

This is an unweighted feasibility reduction for the finite marked ghost model. Sparse weights remain a real optimization problem; Fourier inversion on one measured orbit need not minimize the number of roots.
