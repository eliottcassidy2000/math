# Purely wild cuff gluing can have full nonsplit exponent at every depth

Extend Parmenides's wild norm example from degree \(p\) to degree
\(n=p^a\) for every prime \(p\) and \(a\ge1\).
Take \(F=\mathbb Q_p(\zeta_n)\), put \(\pi=1-\zeta_n\), and let
\(E=F(y)\) with \(y^n=\pi\). Then \(E/F\) is totally ramified
cyclic of degree \(n\), with generator \(T(y)=\zeta_n y\) and
integral basis \(1,y,\ldots,y^{n-1}\) (Eisenstein).
Take \(n^2\) cuffs, so
\[
 W=\{u\in O_E^\times:N_{E/F}(u)^n=1\},\qquad
 B=\{u/T(u):u\in O_E^\times\}.
\]
Then \(W/B\cong\mathbb Z/n^2\), with its order-\(n\) subgroup
the uniformizer charge and its quotient the norm target \(\mu_n\).
The class of \(x=1-y\) is a generator.

In fact \(N(1-y)=1-y^n=\zeta_n\) and the norm target is all
of \(\mu_n\). Hilbert 90 gives the kernel of the norm on \(W/B\)
as \(\mathbb Z/n\) by \(v_E(z)\bmod n\) for a lift \(z/Tz\).
Let \(\mathfrak m=(y)\). For every unit \(u\), the integral
Eisenstein basis shows \(u/Tu\equiv1\bmod\mathfrak m^{n+1}\):
every positive basis power moved by \(T\) has a factor \(y\) and
a factor \(\zeta_n^i-1\) in \(\mathfrak m^n\). So if a norm-one
unit \(z/Tz\) has \(v_E(z)=k\), it is
\(\zeta_n^{-k}\equiv1+k y^n\bmod\mathfrak m^{n+1}\).

Now every nonterminal binomial coefficient of \((1-y)^n\)
is divisible by \(p\); \(v_E(p)=n\varphi(n)\ge n\).
It follows that \(x^n\equiv1-y^n\bmod\mathfrak m^{n+1}\).
For odd \(p\) its coefficient is literally \(-1\); for \(p=2\)
one may replace \(+1\) by \(-1\) in this residue. Its comparison
charge is therefore \(-1\bmod p\), a unit in \(\mathbb Z/n\).
Thus \(x^n\) generates the entire uniformizer charge and \(x\)
has order \(n^2\), the order of the extension. The first residue
bit proves maximal nonsplitting at arbitrary depth by detecting
whether the mark is a primitive element, not by estimating all
of its later digits individually.

This is an exact local obstruction outside the cyclotomic tower.
A scheme gluing the boundary norm sign and uniformizer charge as
separate groups would replace the cyclic group above by
\((\mathbb Z/n)^2\) and lose its exponent.
