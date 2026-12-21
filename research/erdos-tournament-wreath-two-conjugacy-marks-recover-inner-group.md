# Exactly two conjugacy-class marks recover the inner group at the first wreath rung

Let W=F_p^p⋊⟨s⟩ for odd prime p, where s rotates the p cyclic tournament fibres. This is the native tournament automorphism group in the [odd-prime wreath construction](euler-odd-prime-unipotent-tournament-aut-center.md). The nine-point elliptic example is p=3. Inside the *ordinary* next group Aut(W), the common stabilizer of two conjugacy classes is exactly Inn(W): mark a rotation of just one fibre, and the rotation of the fibres themselves. **No individual conjugacy class suffices.** The result recovers the inner image W/Z(W), not the lost center of W.

This sharpens the [signed-carry mark comparison](hadamard-odd-prime-regular-tournament-marks-normalizers.md) and the [inverse-twist asymmetry](erdos-elliptic-inverse-leg-twists-first-ordinary-rung.md). A test of a carry alone cannot replace both marks.

## Ordinary automorphisms and their action on classes

Write V for the base, S for its cyclic shift, and c(v) for the sum of the coordinates. The base V is characteristic: if an elementary abelian subgroup is not contained in V, its intersection with V is fixed by a nonzero power of S and has order at most p, hence the subgroup has order at most p². But |V|=p^p>p². Consequently every automorphism is specified by an invertible A on V and s↦b s^ε, with ε∈F_p^×, c(b)=0 and A S=S^ε A. These conditions also suffice. Identify V with R=F_p[t]/(t^p−1), with S=multiplication by t. Then A=m_u σ_ε, where σ_ε is substitution t↦t^ε and u∈R^×. All b of carry zero can be removed by composing with an inner automorphism from V, since (1−S^ε)V=ker c. The residual base inner automorphisms are multiplication by powers of t.

Base classes are the cyclic-shift orbits of vectors. An outside class consists precisely of the elements v s^j with fixed j≠0 and fixed c(v): conjugation by V adds all of ker c. Under an automorphism as above the indices j are multiplied by ε, and the carry changes by the multiplier u(1), since the displacement added to s^j has carry zero.

## Upper and lower bounds on the number of marks

Mark the base class of 1∈R, a rotation in just one fibre, and the outside class of s, the zero-carry shift of the fibres. The first fixes m_u σ_ε(1)=u up to cyclic rotation, so u must be a power of t. The second forces ε=1. With b removed, that leaves only inner automorphisms.

For an arbitrary single base class, write its representative v=(t−1)^d h with h a unit, unless v=0. For every ε there is a compatible unit u making A(v)=v: the ratio of σ_ε(t−1) to (t−1) has an invertible polynomial representative (its value at 1 is ε), so take the ratio of the two unit parts, after canceling the common power. In particular some ε≠1 fixes the class, and it is not inner. The v=0 case is immediate.

For an arbitrary single outside class, all units u with u(1)=1 and ε=1 fix it. There are p^(p−1) such units, and only p are powers of t. Hence this class also has an outer stabilizer. Indeed even *all* outside classes together leave a residual group of order p^(p−2) in Out(W). The one-fibre class removes those outer actions, whereas the fibre-cycle class removes the remaining outer reparametrization.

This is a two-read threshold for these conjugacy stabilizers. It does not compare all possible encodings or predict the ordinary tower's subsequent centers.
