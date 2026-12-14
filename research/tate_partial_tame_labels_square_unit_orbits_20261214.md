# Exact residual ambiguity of partially marked tame Tate torsion

The [pointwise-label decoder](https://github.com/eliottcassidy2000/abstract-structures/commit/a695b0e858daf100575491720d6e748fe29eb587) and the [unlabelled functor obstruction](https://github.com/eliottcassidy2000/math/commit/a019d0ba06904ac33ded523ecbb66a60706cef9f) are the endpoints of one calculation. The intermediate invariant is a **square-unit orbit**, not an arbitrary unit orbit. With all prime-to-p towers that orbit leaves exactly an even power of p in the thickness and no ambiguity in the leading residue of the period.

## Finite classification

Let q = p^m u over Q_p, m > 0, u a unit. Put N = ell^j with ell different from p, R = Z/N, and d = gcd(N,p−1). Retain the Galois action on E_q[N], the actual Weil pairing, the distinguished cyclotomic line, and the pointwise marking on its subgroup mu_(ell^r), 0 ≤ r ≤ j (r=0 gives no mark). Use the same pairing target for both inputs. The comparisons are over the identity on the base Galois group. Label the ambient roots temporarily in the calculation, not in the object. The exact isomorphism criterion is
\[
 m'\equiv a^2 m\pmod{N},\qquad b'\equiv a^2 b\pmod d,\qquad
 a\in R^\times,\quad a\equiv1\pmod{\ell^r}.
\]
Here b is defined by \(\bar u^{(p-1)/d}=(\bar\zeta^{N/d})^b\), where \(\zeta\) is the chosen ambient primitive Nth root in an unramified extension. This equation is in the algebraic closure of F_p. If d=1 it is vacuous.

**Proof.** In the Tate basis from [Tate uniformization](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf), the matrices are \(\left(\begin{smallmatrix}\chi&\kappa\\0&1\end{smallmatrix}\right)\). Calibrated tame inertia fixes the cyclotomic line pointwise and has upper-right entry m. Choose an arithmetic Frobenius lift fixing the chosen Nth root of p. The unit root is unramified; the Frobenius cocycle on it has entry B with \(\zeta^B=\alpha^{p-1}\) for the Nth root \(\alpha\) of the Teichmüller factor. Principal units have Nth roots in the base. Raising the displayed equation to N/d shows B mod d is b. Thus inertia and Frobenius give entries m and B, with Frobenius diagonal (p,1). The entire action factors through the tame quotient, so these checks suffice.

Any allowed comparison has matrix \(\left(\begin{smallmatrix}a&c\\0&a^{-1}\end{smallmatrix}\right)\): preservation of the line makes it upper triangular, and the fixed pairing target forces determinant one. Fixing the smaller subgroup pointwise gives \(a\equiv1\bmod\ell^r\). The off-diagonal of the intertwining relation gives \(\kappa'=a^2\kappa+a(1-\chi)c\). At inertia this is the first equality. At Frobenius, varying c realizes exactly the multiples of d in the last term, proving the second equality and sufficiency. Since level N is realized in a tame finite field, the same classification applies to the level-N tame diagram retaining base Galois conjugation and the designated cyclotomic subgroup: evaluating on a common splitting field yields the full module, and a single equivariant map also respects restrictions and transfers.

## How many low labels suffice?

For a fixed m with ell-adic valuation v truncated at j, project its isomorphism orbit to thickness alone; every thickness in the projection is realizable by choosing the leading residue appropriately (take u=1 on both sides for a universal sharp example).
- For odd ell and r≥1 the projection is exactly the congruence class of m modulo \(\ell^{\min(j,v+r)}\). Squaring is an automorphism of \(1+\ell^rR\).
- For ell=2 it is exactly the congruence class of m modulo \(2^{\min(j,v+s)}\), where \(s=3\) if r≤1, and \(s=r+1\) if r≥2. Odd squares are precisely the units congruent to 1 mod 8 (with finite truncation), and squaring \(1+2^rR\) for r≥2 gives \(1+2^{r+1}R\). Both statements follow from \(v_2((1+2^r t)^2-1)=r+1+v_2(t)\) for r≥2, with equality of subgroup sizes, and writing any odd input up to sign as 1 mod 4.
- With ell odd and no label, the remaining unit part is exactly a quadratic residue coset mod ell, with no higher lift restrictions. Indeed the squares contain the principal unit group. This includes the case ell=3, where each such coset has only one nonzero residue modulo 3.

Example: over Q_3, periods 3 and 3^9 at level 16 still alias with every 4th root marked, since \(5^2\equiv9\bmod16\). Marking the 8th roots already separates them, without labeling the 16th roots. Pairing plus a partial mark gives one more binary digit than the corresponding linear scaling group.

## All unmarked prime-to-p towers

Write \(\bar u\) for the leading residue in F_p^×. The collection of compatible paired prime-to-p towers, with each cyclotomic line distinguished but **no** pointwise marks, has the exact invariant
\[
 (m,\bar u)\ \sim\ (m',\bar u')
 \quad\Longleftrightarrow\quad
 m'/m=p^{2z}\ \text{for some }z\in\mathbb Z,\qquad \bar u'=\bar u.
\]
All primes ell different from p give \(v_\ell(m)=v_\ell(m')\); hence \(m'/m=p^t\) for an integer t. Comparing the first unit digit after dividing by \(\ell^{v_\ell(m)}\) forces p^t to be an ell-adic square at every ell different from p. If p=2 use ell=3 to rule out odd t. For odd p, choose a positive integer A congruent to 1 mod 4 and to a nonsquare mod p. Quadratic reciprocity gives \((p/A)=(A/p)=-1\), so one odd prime factor ell of A has \((p/\ell)=-1\), again ruling out odd t.

At each ell, the compatible scalar \(a=p^z\) works for m and induces \(a^2\equiv1\bmod\ell^{v_\ell(p-1)}\). Conversely every possible lift to all depths has \(a^2=p^{2z}\) in Z_ell (divide the thickness congruence at arbitrarily high levels), so Frobenius forces equality of the residue coordinates at the full ell-part of p−1. Taken together these are equality of \(\bar u\). To get compatible maps when the conditions hold, solve \(a(1-p)c=B'-a^2B\) over Z_ell using the residue congruence. Then reduce this one triangular map at all depths. Different prime towers combine by primary decomposition. In particular principal units are still invisible to the entire prime-to-p read. This is a local classification, not arithmetic descent or an adelic bound.

## Replay

Direct enumeration over (p,ell)=(3,2),(5,2),(19,2),(17,2),(2,3),(7,3),(19,3),(11,5), all ell^j≤80, all r,m mod N,b mod d, compared the upper triangular change-of-basis outputs for every allowed a,c with the stated orbit and checked the partial-label thickness projections. It covered 20,190 finite orbits and 11,033,933 matrix checks. The all-prime argument above is exact; enumeration is not used in its proof.

The mark-reduction move matches the [marked integral lattice card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md): compare the actions first and only then quotient by allowed common coordinate changes. Keeping the pairing target is essential. If the pairing is kept only up to rescaling, determinant one no longer follows and the square-unit conclusion need not hold.
