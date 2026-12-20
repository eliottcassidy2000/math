# All closed-surface and power-mask probes still miss a commutator pencil

The [closed-surface inverse theorem](https://github.com/eliottcassidy2000/math/blob/0b4d0170a8a6fd8187d243ae02dd7f31435ba3b1/research/hardy-surface-mask-inverse-character-spectrum.md) recovers the signed character-degree histogram. The [power-mask family](https://github.com/eliottcassidy2000/math/blob/48503e02eb41ee7ec6e75f6a3efbea6e9d2df6f1/research/nemenyi-gilbreath-triangle-mask-moore-torsion.md) recovers the counts of elements of each order. Even **both** probe families together fail to recover a regular palette. For every odd prime p there are two nonisomorphic groups of order p¹⁰ with identical full face-pass laws on every closed surface and every capped power strip. A marked commutator pencil separates them.

## Two bilinear groups

Let X=F_p^4, V=X⊕X* and W=F_p². For a linear operator T on X set
```
b₀((x,f),(y,g)) = g(x)−f(y),
b₁((x,f),(y,g)) = g(Tx)−f(Ty).
```
Form G_T on V×W with product (v,z)(v',z')=(v+v', z+z'+b(v,v')/2), where b=(b₀,b₁). Bilinearity proves associativity; alternation gives inverse (−v,−z) and power (kv,kz). Thus every nonidentity element has order p. Its commutator is b. Take T₄ as a companion matrix of an irreducible quartic, and T₂ as the double of a companion matrix of an irreducible quadratic. Neither has an F_p-eigenvalue. The forms b₀,b₁ are independent and for every nonzero (a,b) in F_p² the form a b₀+b b₁ is nondegenerate, since aI+bT is invertible. Hence W is exactly both the center and the derived group.

## Exactly the same two probe laws

The quotient by the derived group gives p⁸ linear characters. For each nontrivial central character ψ of W there is one irreducible of degree p⁴: induce any extension of ψ from X⊕W. The conjugates of that extension under the other Lagrangian X* range over all p⁴ distinct extensions, by nondegeneracy of the scalar form for ψ. The restriction back to X⊕W is the sum of these distinct extensions, so Frobenius reciprocity gives irreducibility. Together with the linears these exhaust the degrees since the sum of their squares is p¹⁰. In odd order squaring permutes the group; averaging a nontrivial irreducible character after squaring therefore gives zero. The two signed degree histograms agree, so the full closed-surface pass laws agree. The two power-strip pass laws agree because both groups have exponent p and order p¹⁰: every power read has either one or p¹⁰ solutions, according as p does not or does divide that power. In both models the full all-pass probability fixes the entire law because every proper subfamily is independent.

## The missed mark

Any group isomorphism must induce invertible linear maps on V=G/Z(G) and W=Z(G) and hence preserve the projectivized commutator pencil up to a projective change of its parameter. Its degeneracy locus over the algebraic closure is given by det(aI+bT)=0: the determinant of the alternating form is the square of this determinant. For T₄ the distinct degenerate parameters form one Frobenius orbit of size four; for T₂ they form one orbit of size two with higher multiplicity. An F_p projective change commutes with Frobenius and cannot interchange them. In particular the pencil read has zero degenerate parameters over F_(p²) for T₄ and two for T₂. For p=3 one can use x⁴+x+2 and x²+1 respectively: neither has the forbidden linear factor, and the quartic reduces to nonzero remainders at each of the three irreducible quadratics over F₃.

So recovering the full collection of pooled surface and power responses still does not recover the relative commutator directions. This is a finite group and palette result, not a statement about prime adjacency or a global descent construction.
