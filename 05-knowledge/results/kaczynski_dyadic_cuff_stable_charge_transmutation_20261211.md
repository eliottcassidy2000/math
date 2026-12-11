# The low dyadic sign survives as the highest uniformizer bit

This is a consequence of Euler's dyadic cuff shear at the real-to-mixed
transition (seminar, 2026-12-11). It identifies the marked map into
the stable layer, rather than only the shallow groups at each depth.

Take \(b\equiv-1\bmod4\) with \(c=v_2(b+1)\ge3\) finite, and take
an integer cuff length \(d\) with \(s=v_2(d)\ge2\). Let \(W_a/B_a\)
be the exact cuff kernel modulo unit coboundaries in the fixed field
of \(T^d\) at level \(K_a=\mathbb Q_2(\zeta_{2^a})\), for \(T=\sigma_b\).
Then the stable shallow group, at and beyond \(a=c+s\), is
\(\mathbb Z/2^s\). The norm sign at level \(c\), modulo its uniformizer
bit, injects into this stable group as the unique nonzero class of
order two. In contrast, the uniformizer bit at level \(c\) dies.

**Proof.** For \(a\ge c+1\) and before saturation, put \(j=a-c\).
LTE gives order \(2^j\) for \(T\); the base fixed field is the same
at every such level. The cuff condition is
\(N_{K_a/F}(u)^{d/2^j}=1\), and the only roots of unity in \(F\)
are \(\pm1\) since \(b\equiv-1\bmod4\).
The Hilbert-90 comparison charge in the norm-one fiber is valuation
modulo \(2^j\). When a sign fiber is present (\(j<s\)), the primitive
root yields its canonical section: its norm is \(-1\) and its square
is a root coboundary, as follows from \(v_2(1-b)=1\).
At the next level the norm of any embedded element is the square of
the old norm. Thus a sign representative that is a root of unity
lands in the zero comparison class, because it becomes a norm-one
root and all norm-one roots at the new level are coboundaries.
The valuation charge \(x\) maps to \(2x\), using the same
Hilbert-90 lift and the ramification index of the extension.

At the first mixed level \(j=1\), the old norm \(-1\) witness differs
from the new primitive-root witness by an element of comparison
charge \(1\). Indeed the old unit is \(1\bmod\pi^2\) for
\(\pi=\zeta_{2^{c+1}}-1\), while the new primitive root is
\(1+\pi\); the ratio has norm one but is not \(1\bmod\pi^2\).
Every unit coboundary is \(1\bmod\pi^2\) since the quadratic
transport has lower break one (\(v_{K_{c+1}}(T\pi-\pi)=2\)).
The old uniformizer class maps to zero since its lift valuation
doubles modulo 2. It follows that an old norm \(-1\) class maps
to \((1,-1)\) at \(j=1\), then to \(2^{j-1}\) in the charge at
every \(j\ge2\). At \(j=s\) the cuff power is odd and there is
no sign fiber, exactly as claimed. All higher levels leave \(E=K_{c+s}\)
and its quotient unchanged, by the fixed-field condition.

Thus an earlier sign not represented by a root of unity is not lost
when the visible sign eventually disappears. It is transported to
the highest charge bit in the stable marked group. This is another
finite local test, not a construction of global arithmetic descent.
