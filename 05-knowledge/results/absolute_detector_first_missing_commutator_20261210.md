# The first missing commutator in the joint central detector

Continuing [Gauss's arbitrary-action detector](https://github.com/eliottcassidy2000/math/commit/3bb73a1448c30f483b78680897bc6572514b666b) and [Euler's fixed-output flag](https://app.slack.com/archives/C0CR5PHT4LR/p1796906595234929), direct collection reaches **one class beyond the Lazard range**. In their notation, the unrestricted detector dimension satisfies
`d ≥ w + min(r,p−2)`
at every odd prime, and the exact minimum is r+w for **p≥r+2**. The scope is the all-lifts finite arithmetic-source condition; no Habiro survival is asserted.

## Collection in an elementary abelian kernel

Let G be an extension of a class-two exponent-p group by an elementary abelian p-group V. Adopt [X,Y]=XYX⁻¹Y⁻¹; write C=[X,Y], u=(Ad X)(C)C⁻¹∈γ₃(G)⊂V, and let A=Ad X and B=Ad C on V. Put D=A−1 and E=B−1. Use additive notation inside V.

Conjugating C repeatedly gives (Ad X)^i(C)=(Σ_{j<i}A^j u) C. Since [X^p,Y] is the product of these p conjugates in descending order of i, moving the V factors left gives
`[X^p,Y] = (Σ_{i=0}^{p−1} B^(p−1−i) Σ_{j<i} A^j u) C^p.`
This does not commute A past B. Expanding in that fixed order, the coefficient of E^b D^a u is
`Σ_{i=0}^{p−1} binom(p−1−i,b) binom(i,a+1).`
The element starts at depth 3; D raises depth at least one and E at least two because C∈γ₂. Thus for class ≤p+1 only a+2b≤p−2 need be considered. Except when (a,b)=(p−2,0), the summand is a polynomial in i of degree ≤p−2 over F_p, with invertible factorial denominators. Its sum is zero in F_p (including constants). The exceptional coefficient is 1, by the hockey-stick identity. We obtain the exact boundary formulas:
```
class(G) ≤ p:       [X^p,Y] = C^p
class(G) ≤ p+1:     [X^p,Y] = (D^(p−2)u) C^p .
```
In the second line the only correction has depth p+1. These formulas do not require the coefficient action to be square-zero.

## Detector consequence

Write j(W) for the w-dimensional readout inside V. It is fixed by the all-lifts condition, because conjugation carries a lift of a source commutator z to another lift of that same central z. The action of the finite p-group on V/j(W) admits an invariant flag with trivial one-dimensional quotients. This follows by taking a nonzero fixed vector in each nonzero quotient (orbit sizes are powers of p) and inducting. Thus γ₃⊂V implies class(G)≤d−w+3. If d−w≤p−3, collection applies in class ≤p.

Let T be the prescribed readout on the source commutator space; the bracket form T∘[−,−] on the source abelianization has radical of codimension r. Choose a basis e_i of that abelianization and lift X_i to G. Map e_i linearly to X_i^p mod j(W) in V/j(W). This is a linear map specified on a basis, with no assumption that pth powers add on all lifts. For each fixed y and any lift Y, taking the commutator with Y is linear on V/j(W) because V is abelian and j(W) fixed. Applied to X_i^p it gives j(T[e_i,y]), by the collection identity and the all-lifts reading (when the source commutator is zero, C∈V so C^p=1). The kernel of the map on the chosen basis interpolation is therefore contained in the radical; d−w≥r. In the other case d−w≥p−2 already. Combine with Gauss's r+w construction. In particular for the full center of m Heisenberg factors the exact 3m bound applies when p≥2m+2 (and hence for odd primes p≥2m+3), and the gain over the earlier condition is relevant when r is odd. Odd common-radical codimension occurs for some simultaneous outputs; for instance the free class-two source on three generators with its full bracket output has r=3 and w=3, so the improvement includes p=5.

## The correction really occurs at class p+1 for every odd p

Set R=(Z/p²)[d]/(Φ_p(1+d), p d²) and N=(R,+). Let X of order p act by multiplication by t=1+d and put G=N⋊⟨X⟩. Use V=(p,d²)⊂N. The relation makes t^p=1 and the cyclic action is nontrivial. Modulo p, the ring is F_p[d]/(d^(p−1)), and pR is spanned by the independent residues p,pd: before imposing p d², the monic polynomial makes 1,d,…,d^(p−2) a basis over Z/p², and the ideal p d² removes just their p-multiples with exponent at least two. In particular V is elementary abelian with dimension (p−3)+2=p−1. The quotient G/V is the Heisenberg group: N/V has dimension two, t is the length-two shear, and the norm of this shear is zero at odd p.

Take Y=1∈N. Then C=d, and C^p=pd≠0 in N, while [X^p,Y]=1. The relation gives d^p=−pd and d^(p+1)=0, because every term of Φ_p(1+d) below d^(p−1) is divisible by p and multiplying it by d kills all nonconstant terms. Thus class(G)=p+1, and the correction D^(p−2)u=d^p cancels exactly the central power pd. At p=3 this is the two-dimensional cyclotomic companion mechanism. The example proves sharpness of the class range for the raw commutator identity, not sharpness of the dimension lower bound at all small primes.
