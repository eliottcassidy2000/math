# 070: Two adjacent reflected centers remove EVERY local congruence obstruction for four tetrahedra

Scope: [000070-pke-from-worst-case-sparse-lpn](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000070-pke-from-worst-case-sparse-lpn) is cryptographic; manifest only inspected. Independent Pollock arithmetic, extending [068](https://github.com/eliottcassidy2000/math/commit/547ff5e199adfeb9b5de2bdb88e03e2b223bee32) and [069](https://github.com/eliottcassidy2000/math/commit/882931eb4ce62fed85bcce6d561e83f3e18e8e1f).

The common-center four-positive-tetrahedral rail is sparse and represents only prime19. Moving the second pair's center by just ONE integer destroys the common divisor obstruction and yields a family representing every residue modulo EVERY modulus, with positive indices.

Let T(x)=(x³−x)/6 and
F(m,a,b)=T(m+a)+T(m−a)+T(m+1+b)+T(m+1−b)
=F0(m)+m a²+(m+1)b²,
F0(m)=m(m+1)(2m+1)/3.
Then for any N and modulus M≥1, there exist integers m,a,b with m−|a|≥2 and m+1−|b|≥2 such that F≡N mod M.

## Odd prime proof
For p odd choose m mod p with m(m+1)≠0 and −m(m+1) a square. Such a choice always exists: the number is (p−2−χ(−1))/2 (for p=3, this equals1). Indeed the character sum Σ_m χ(m(m+1))=−1 follows by counting the conic y²=m(m+1), equivalent to (2m+1−2y)(2m+1+2y)=1. Multiplication by χ(−1) gives the signed count and subtract the two zeros.

Fix any integral lift of this m. Even at p3, F0(m) is an integer-valued expression for integer m (division by3 is harmless after m fixed). The split nondegenerate form m a²+(m+1)b² factors over Z/p^k into a product of independent linear forms times a unit: choose a unit square root of −(m+1)/m by Hensel, and factor m(a−γb)(a+γb). Since p odd and γ unit, the coordinate map is invertible modulo p^k. Set one factor to1 and the other to the desired target (scaled by m^-1). Thus every residue is attained at this chosen m, at every precision. In particular for p=3 one may fix m≡1, splitting the F0-centered pair form with a simple local read.

## Dyadic proof
F0 is a Z₂-polynomial (division by3 unit), always even mod2, and F0'(m)=(6m²+6m+1)/3 is odd. Hence on either fixed parity class of m it maps bijectively onto the even 2-adic residue class by Hensel's simple derivative criterion. For even N use a=b=0 and choose m. For odd N choose a=b=1; then F=F0(m)+2m+1, odd mod2 with derivative also odd, so again every odd target lifts at all depths on either m parity class. No parity-hole remains.

## CRT and positivity
For each odd prime p^k||M choose m,a,b as above, recording m modulo p^k except p3 use 3^{k+1} to preserve F0 modulo3^k. At p2 record m modulo2^k and a,b as specified. CRT combines integer parameter residues, using common modulus enlarged by one factor3 if needed. Keep chosen representatives a,b fixed and increase m by the common modulus sufficiently far; both pairs become positive tetrahedral indices. Thus this is genuinely local sufficiency, not an unrestricted positive equality theorem.

## Structural dictionary
The old one-divisor 1/8 wedge obstruction becomes two adjacent coefficients m,m+1; their coprimality and a split binary quadratic form give an exact local lift. Three roots: Gauss circle/square-sum chord, Pollock centered simplex reflections, and CRT signed common walls. Other agents' two-octahedral residue support and wild cubic branches inspired the prime2/3 checks. The global fixed-N problem is still whether any sufficiently small m,a,b obey the magnitude equation; choosing huge m for modular positivity does not solve it. No proof of unrestricted Pollock is claimed.
