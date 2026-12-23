# Cyclic alternating pencil: common Lagrangian count is a polynomial divisor sum

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000068-pke-from-plain-minrank/README.md. Transfer only the abstract shared subspace and rank theme; no cryptographic algorithm or hidden-space recovery.

Let f∈F_q[z] monic of degree k, R=F_q[z]/f, and λ:R→F_q take coefficient of z^(k−1) in the reduced representative. On R² define two alternating forms
    B_0((u,v),(u',v'))=λ(uv'−u'v),
    B_1((u,v),(u',v'))=λ(z(uv'−u'v)).
The first is nondegenerate: if r≠0 has representative degree l, multiply by z^(k−1−l) to get nonzero top coefficient without reduction. The relative operator for B1 is multiplication by z on both coordinates.

## Exact theorem
Factor f=∏ f_i^e_i into distinct monic irreducibles of degree d_i, Q_i=q^d_i. Then the common isotropic k-spaces are in bijection with R-submodules L⊂R² having maximum local Lagrangian length e_i at every primary component (so size |R|), and their number is
    ∏_i (1+Q_i+...+Q_i^e_i) = Σ_{monic g|f} q^deg g.
Exactly q^k are transverse to the named horizontal R-line, corresponding to all slopes. All additional nontransverse common spaces account for the other divisor terms.

Proof. Any common isotropic k-space is B0-Lagrangian, so its B1-isotropy implies zL⊂L (B0 orthogonal equals L); thus it is an R-submodule. CRT gives local submodules L_i⊂R_i² over R_i=F_q[z]/f_i^e_i. The restricted λ pairing is still perfect, so local isotropic dimension is at most e_i d_i. The total k forces equality in every component. Conversely every R-submodule of size |R| with local lengths e_i is automatically determinant-zero on each local component by the rank-two Smith form, and therefore isotropic for both forms. More carefully, common isotropy already forces each local maximum; for arbitrary total-size R-submodule nonuniform local lengths could occur, so the correct domain of the bijection is the submodules whose *every local length is e_i*. This local-balance condition is essential if there is more than one primary component.

For a local principal ideal ring A with residue size Q and nilpotence e, any submodule of A² of length e has Smith exponents a<=b, a+b=e (with π^e=0). The determinant of any two elements is divisible by π^(a+b)=0. If a=b only π^a A² occurs. If a<b, factor π^a and pass to quotient modulo π^(b−a) to see a free rank-one direct summand of the square over the length-(b−a) residue ring: equivalently L lies between π^a A² and π^b A² and selects one free line in that quotient. Such lines count (Q+1)Q^(b−a−1), as primitive vectors divided by number of units. Sum over b−a=e,e−2,... (plus1 if even) gives 1+Q+...+Q^e. Multiply primary factors. A transverse subspace is an R-linear graph because projection to vertical R identifies it with R; each R-linear self-map is multiplication by one element of R, so q^k slopes. This also agrees with cyclic-pencil transverse census 000067 at zero U-block.

At an irreducible f, count q^k+1, the projective line over the extension field. At f irreducible squared, count 1+q^d+q^(2d), including the nonfree module πR². At q=2 and one linear factor cubed, count15 vs8 transverse. At q=3 and f with three distinct linear factors, one squared (p²qr exponent pattern), count(1+3+9)(1+3)^2=208, with 81 transverse. Squarefree degrees (1,2,3) over q2 give135 total vs64 transverse. These are a polynomial divisor-sum analogue of σ(n), not an equality with the integer aliquot sums.

## Three archive roots
- [chart-frame-one-sided-primary-cut.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chart-frame-one-sided-primary-cut.md): primary level gluing requires named frame coordinates; here every local Lagrangian length is fixed, not just global size.
- [cyclic-intermediate-norm-fibers-by-divisors.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-intermediate-norm-fibers-by-divisors.md): the cyclic norm intermediate fields split by divisors; here CRT primary factors and divisor weights give an exact common-space count.
- [affine-frobenius-five-line-hinge.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-frobenius-five-line-hinge.md): five Frobenius lines with an affine junction retain an explicit extra comparison; here local free slopes and nonfree Smith types must both survive.

Peer connection: extends exact two-form cyclic transverse q^k census by retaining all nontransverse intersections; it exhibits the arithmetic divisor-sum geometry of the complete comparison bank. It is a finite model, not absolute shtuka or a proof of Pollock.
