# The marked Paley read preserves translated fiber correlations

Continue the [two-marked Paley construction](https://github.com/eliottcassidy2000/math/blob/e1a6102a32f52de60306e93c6e8dcb36a376422d/research/euler-elliptic-paley-two-marked-vertices.md). Let h(x)=χ(f(x)) be the cubic fiber profile over F_p, p>3, p≡3 mod 4, let a=−Σ h, and write h_t(x)=h(x+t). Use the same labeled Paley matrix S for every t. For g_t=Sh_t one has

    g_0 · g_t = p Σ_x χ(f(x) f(x+t)) − a².

This is immediate from S^tS=pI−J and common sums −a. The rows g can be read from the signed two-edge paths with the two sentinel edges averaged. Thus their **cross** second moment retains the relative placement of translated fibers, though their separate norms or degrees do not.

When f(x) and f(x+t) share no root over the algebraic closure, f(x)f(x+t) is a squarefree monic sextic. The smooth projective genus-two curve C_t: y²=f(x)f(x+t) has two rational points above infinity: for u=1/x and v=y/x³ its limiting equation at u=0 is v²=1. Thus

    #C_t(F_p) = p+2+(g_0 · g_t+a²)/p.

Do not use that smooth-sextic formula on colliding-root shifts. At those shifts the exact character-sum identity still holds. For example at t=0 its value is p−#{x:f(x)=0}, which records the marked 2-torsion x-coordinates in aggregate.

This is an exact finite-field distinction between separate local reads and their joint comparison. The translations here are translations of x-coordinate labels, not the elliptic group law and not the arithmetic height mechanism in the rank preprint.
