# Infinite local logarithmic overlap is exactly the multiplicative p-power pullback

This complements [Hadamard's global fixed-mark obstruction](https://github.com/eliottcassidy2000/math/blob/fa670c52d2f36f3f0c9d38833eb8d69e9deaf680/research/project03-infinite-marked-logarithmic-overlap-obstruction.md) and [Erdős's normalized local jet comparison](https://github.com/eliottcassidy2000/math/blob/50891528af34a697bf0f90892ae243cd6e4ba6af/research/project03-normalized-jet-logarithmic-marked-lattice.md). Write U=log(1+T), S=(1+T)^p−1. Inside Q_p[[T]], for **every** prime p,
```
Z_p[[T]] ∩ Z_p[[U]]  =  Z_p[[S]] .
```
The intersection is nonconstant at a fixed prime, but the surviving power series factor through the p-power map, exactly, not just modulo p. This is a result about two literal charts of the multiplicative formal group; it is not a construction of an absolute shtuka.

## Two-prime ideas become one local torsion read

If H(T)=F(log(1+T)) with H,F integral, both germs agree on a disk that contains the entire first torsion layer μ_p−1. Indeed choose c strictly between 1/p and 1/(p−1), and radius r=p^(−c) in the value group of C_p. For each n≥1, v_p(n)≤n/p (use p^k≥pk if k=v_p(n)≥1), so every log coefficient term on the disk has norm at most p^(−n(c−1/p)). Thus log has norm strictly less than one there, making the composition converge. The disk includes every ζ−1 with ζ^p=1 by v_p(ζ−1)=1/(p−1) for ζ≠1, from the Eisenstein cyclotomic polynomial in ζ−1. It is preserved by T↦ζ(1+T)−1. The multiplicative logarithm kills ζ and gives H(ζ(1+T)−1)=H(T) on that disk, hence on the open unit disk by analytic identity. The log identity itself follows by differentiating with respect to T and evaluating at T=0; log ζ=0 follows from the formal log product identity evaluated in the open unit disk. No invariance under all higher p-power torsion is asserted.

## Descent with no division by p

Z_p[[T]] is freely spanned over Z_p[[S]] by (1+T)^i for 0≤i<p. Mod p this is the direct decomposition by T-exponents modulo p (S becomes T^p), followed by a unit triangular basis change. Lift the decomposition digit by digit p-adically; uniqueness follows by reducing modulo p and iterating. Write H=Σ(1+T)^i G_i(S). Evaluating at the p torsion translates and applying the character matrix over C_p gives G_i(S(T))=0 for i>0 (pointwise on a small disk, hence formally). It follows that H=G_0(S) with G_0 integral. The descent uses the character matrix only to show the vanishing of already integral components; no integral averaging by 1/p is required.

Conversely S=exp(pU)−1 has integral coefficients in U: v_p(p^n/n!)≥1 for n≥1 by the factorial formula. Any G(S) with G integral therefore gives both charts.

## Consequences for the moving mark and numerical search

- A first nonconstant coefficient in grade j is divisible by p^j, **locally at infinite depth**, not just p for p>j. The ideal is exactly p^j Z_p, attained by S^j. Indeed S has linear coefficient p in either frame.
- For each fixed p,j the same ideal for the leading coefficient eventually holds at finite depth: otherwise compactness of Z_p[[U]] in the coefficientwise topology yields a compatible limit, keeping lower grades zero and the leading coefficient outside p^j Z_p. The integrality constraints at each degree are closed and involve only finitely many coefficients. This says nothing about a uniform effective depth in p,j; such a bound is needed for sharper global height estimates.
- For a polynomial H in the ordinary coordinate over Q, exact local overlap at every p in a finite set A implies H belongs to Q[(1+T)^M], where M=∏_(p in A) p. Indeed each local analytic identity is a polynomial identity over the corresponding roots-of-unity field, so in the monomial basis in 1+T every nonzero exponent is divisible by every p. Nonconstant degree is thus at least M, attained by (1+T)^M, which has integral coefficients in both frames at all the chosen primes. With the first nonconstant grade fixed to j, the sharp degree is jM, attained by ((1+T)^M−1)^j. This is an exact height-versus-degree analogue for polynomials; no substitution of a different local chart is being called a global construction.
