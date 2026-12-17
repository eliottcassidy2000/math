# The non-split hard-window band via the cyclic fixed field

The [full-boundary split-window result](https://github.com/eliottcassidy2000/math/blob/ddb8632028a06ad42823cc60809cdab9550d2465/research/erh-split-prime-hard-window-full-boundary-little-o.md) extends to every named Frobenius conjugacy class and every fixed Galois number-field extension L/K. Let σ be a representative, H=⟨σ⟩, E=L^H, m=|H|, z=|C_G(σ)|. For good primes v of K, as a→∞ uniformly in b≥a,
```
Σ_(a≤log Nv≤b; Frob_v∈[σ]) 1/Nv = (1/z)log(b/a) + o_(L/K)(1/a).
```
The unit-mass endpoint consequently has norm ratio 1+o(1) to exp(e^z a). If one restricts to absolute residue degree one in K, the same result holds, with the same leading constant. A prime of higher absolute degree contributes only an exponentially small tail in a. No quantitative field uniformity or general Artin holomorphy is used.

## The exact log-band ledger

For Re(s)>1 let P_σ(s) be the class's unramified prime-ideal series over K, with term (Nv)^(-s). Form the cyclic generator series A_σ(s) over E by counting primes with relative Frobenius σ. In [M50899](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M50899.lean#L63-L112) the fixed-field incidence compares these counts. At the level of series the [exact power-class identity](https://github.com/eliottcassidy2000/math/blob/6dea1714f7386dfccf33d53a833a63531a4a1c92/research/chebotarev-power-class-mobius-inversion-over-general-base.md) gives
```
(m/z) A_σ(s) = P_σ(s) + R₁(s),
```
where R₁ is holomorphic on Re(s)>1/2: nontrivial relative degrees occur at fs with f≥2, and the finitely many ramified exceptions contribute entire prime monomials.

Use character orthogonality in the cyclic group H and the absolutely convergent Euler logs. If L_E(s,χ) denotes its one-dimensional Artin/Hecke function, then
```
P_σ(s) = (1/z) Σ_(χ∈Ĥ) overline(χ(σ)) log L_E(s,χ) + R₂(s),
```
with R₂ holomorphic on Re(s)>1/2. The k≥2 Euler repetitions are absolutely convergent there, uniformly on compact subsets. Finitely many omitted or ramified local logarithms are also holomorphic there, since their Euler roots have modulus at most one and Nv>1. The coefficients are complex on purpose: replacing the weighted logarithms by the unweighted Dedekind product would erase a named cyclic generator.

The only analytic input for the boundary is [abelian class field theory and Hecke continuation](https://www.math.uchicago.edu/~emerton/pdffiles/reciprocity.pdf#page=31). Each nontrivial factor is holomorphic near the full boundary line; the trivial factor is ζ_E. The product is ζ_L, which is nonzero on the line away from s=1 by the elementary Euler positivity argument in the split-window proof. Since the factors have no poles there, none can vanish there either. At 1 both Dedekind functions have simple poles with nonzero residues, so the product of nontrivial factors is also nonzero; each is holomorphic and nonzero. Thus every term has a local logarithm across every boundary point except the trivial pole, which supplies exactly −(1/z)log(s−1).

## Transfer and what a finite interior band sees

Apply the same arbitrarily-wide fixed-band smoothing proof to the **positive** class prime measure. Its Laplace difference from dt/(z t) on [1,∞) has every compact imaginary segment available. This proves the uniform hard-window estimate and the endpoint statement. For the absolute-degree filter, there are at most [K:Q] terms over each rational p of each residue degree f≥2. For each fixed f the omitted reciprocal tail is O_K((exp(a/f))^(1−f)), by bounding with the sum over all integers; the finite sum over degrees is O_K(exp(−a/2)).

For a compact band continued *left* of Re(s)=1 but still inside Re(s)>1/2, this ledger also specifies which singularities matter. Away from 1, a common zero or pole at s₀ contributes a log coefficient (1/z)Σ_χ overline(χ(σ)) ord_(s₀) L_E(s,χ). The class series extends holomorphically through that point exactly when this signed coefficient is zero. Thus a band free of all cyclic Hecke zeros is sufficient but not necessary; the exact obstruction is the weighted divisor. This is an analytic consequence of the named projection, not an assertion of effective width or of access to those marks from permutation splitting alone.