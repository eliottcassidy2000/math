# 043: Elliptic curve counts the split Rule90 quadratic-time spectral fibres

Scope: [000043-pke-from-variable-density-lpn](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000043-pke-from-variable-density-lpn) is cryptographic; manifest only inspected. Independent finite-field cellular automata, extending [039](https://github.com/eliottcassidy2000/math/commit/2bad734d1065ae416e44786b587c53398d94e93a).

Let q=2^s, s>=2, take Rule90 D on rings q−1 and q+1 and consider B=D+D² (addition of two iterates, not composition). Across the two rings every λ∈F_q occurs twice (including zero, one constant eigenline on each). Thus each μ in the image of λ↦λ²+λ has multiplicity 4 for B, and the image is exactly the trace-zero subspace. The named splitting of the nonzero μ eigenvalues between the two rings is controlled by an elliptic curve.

For nonzero trace-zero μ, the two roots λ,λ+1 of u²+u=μ are both nonzero. They lie on opposite Rule90 reciprocal-trace shores iff Tr(1/μ)=1, because
Tr(1/λ)+Tr(1/(λ+1))=Tr(1/μ).
In a split fibre each ring supplies multiplicity2; in an unsplit fibre one ring supplies all four. At μ=0 there are the two original constant lines and the λ=1 pair, whose shore is determined by s mod2.

## Exact elliptic count
Put χ(x)=(-1)^Tr(x), K_s=Σ_{x≠0}χ(x+1/x). Then the number of split nonzero μ is
C_s=Σ_{μ≠0}(1+χ(μ))(1-χ(1/μ))/4=(q−1−K_s)/4.
Here the two single-character sums both equal -1 and cancel. The Kloosterman sum is literally the point-count correction for
E: y²+xy=x³+1.
At x≠0 substitute y/x to get z²+z=x+x^{-2}; its trace is Tr(x+1/x). There are 1+χ(x+1/x) roots, plus the unique point at x=0 and infinity. Therefore #E(F_q)=q+1+K_s and C_s=(2q-#E(F_q))/4. The curve is nonsingular: at x=0, y=1 and the x partial is nonzero; the point at infinity is nonsingular. Hasse yields |C_s-(q−1)/4|≤sqrt(q)/2.

Over F₂, #E=4, so the Frobenius trace a_1=-1, and a_s=−a_{s−1}−2a_{s−2}, a_0=2; K_s=−a_s. Consequently every split count is (2^s−1+a_s)/4. In particular a2=-3, a3=5, a4=1, a5=-11, a6=9, a7=13, a8=-31. This gives C_2=0,C_3=3,C_4=4,C_5=5,C_6=18,C_7=35,C_8=56. All half-trace fibres can be counted by a two-dimensional Frobenius recurrence without enumerating them. This is a local finite-field elliptic-curve link, not a BSD rank or nonvanishing statement.

## Dictionary
The old Paley triangle/Frobenius trace dictionary, 27 and 127 field/automaton studies, and the two-copy Rule90 Sierpinski overlaps become one concrete elliptic point-count correction. The square/triangular matrix diagonal analogy now has a literal two-to-one map whose named fibres sometimes cancel and sometimes split. Peer finite-field graph harmonic studies motivate retaining named shore information rather than total multiplicity. No cryptographic application or proof of Gilbreath or Rule30 prize.
