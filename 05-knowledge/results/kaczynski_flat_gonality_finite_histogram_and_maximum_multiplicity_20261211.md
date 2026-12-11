# The exact finite gonality histogram and the arithmetic of its maximum

[Euler's finite maximum](https://app.slack.com/archives/C0CR5PHT4LR/p1796998131364569) determines the largest gonality among nonzero slopes modulo odd prime p, and [Gauss independently obtained its peak multiplicities](https://github.com/eliottcassidy2000/math/blob/30139592b0212cdc16a508eb4380c8cde7664cd5/05-knowledge/results/gauss_flat_hodge_prime_gonality_maximizer_divisor_law_20261211.md). Here is an exact formula for **every degree**, with a particularly short divisor count at even maxima.

For each integer 2≤T≤floor(sqrt(2p)), enumerate a with
```
 0≤a≤T−2,   a≡T mod 2,   y=(T−a)/2,   gcd(y,T)=1.
```
Let k be the representative in 1,...,T−1 of −p/y modulo T. Put K=2p−T². Then a contributes
```
    0  if ak>K;
    4  if 0< a and ak<K;
    2  if 0< a and ak=K;
    2  if a=0 (necessarily T=2).
```
The sum is exactly the number of slopes with gonality T. At odd T one can enumerate instead the factor pairs (a,k) of the positive integers K−jT, with a odd in [1,T−2], k in [1,T−1], and j≥0. The j=0 pairs have weight two, every other pair weight four. For an odd maximum there are at most three candidate integers to factor (at most two when it is already the Minkowski floor).

## One marked shortest vector determines the obstruction

Use the parity sublattice coordinates U=x+y,V=x−y, and rotate/reflect the selected ray to v=(T,a) with x≥y>0. The original ray is primitive: its ordinary gcd is invertible mod p and could otherwise be divided out. Conversely a primitive v names the index-p slope lattice. Let D=2p. An oriented complementary column w=(b,c) of determinant D with 0≤b<T is unique. Indeed c≡b mod 2 and T c−a b=D give yb≡p mod T. Hence 1≤b<T and k=T−b as in the formula. Both residues are nonzero because 2≤T<p.

Any independent vector shorter than T has determinant with v of magnitude at most (T+a)(T−1)<2D, so the determinant must be ±D. After choosing its sign, its U coordinate in (−T,T) forces it to be w or w−v. The first has c≥D/T>T. The second has positive V coordinate (D−ak)/T. It is therefore shorter exactly if ak>K, and has length exactly T exactly if ak=K. A collinear shorter vector is excluded by primitivity. The [two-ray lemma](kaczynski_flat_hodge_eigen_gonality_explicit_lattice_distribution_20261211.md) prevents a third ray (T<sqrt(2p) for odd prime p). When a>0, signs and swapping x,y give four marked rays, and a tied slope counts twice among marked rays. When a=0 there are only two. This proves the histogram. For odd T the inversion condition is equivalently ak≡K mod T; a solution automatically has gcd(a,T)=1 since p is a unit, proving the divisor form.

## Even maxima have a pure odd-divisor answer

Let T=2m=floor(sqrt(2p)), m≥2, and write p=2m²+m+s. In the attainable even range 1≤s≤m−1, the number of slopes reaching T is exactly
```
                         4 τ(s_odd),
```
where s_odd is the odd part of s. Write a=2d, y=m−d. An invertible y is odd, so k is odd. The congruence reduces to dk≡s mod 2m and the width inequality to dk≤m+s; hence dk=s. Conversely each positive odd divisor k of s gives d=s/k<m, and (m−d)k≡−p mod 2m forces the needed invertibility. No tie occurs at an even length. In the even parity gap s≤0, the same calculation leaves no solution (s=0 at prime p only in the small case p=3). This proves the even parity obstruction and counts all its attainable extremizers without scanning slopes. For example at p=1009 there are eight extremal slopes, all with degree 44.

## Prime densities and a lower-order divisor law

A quarter of primes lose one from the Minkowski floor. Indeed write sqrt(p/2)=m+α with α∈[0,1). The missing-even window is α∈[0,1/4+O(1/m)), while the attainable even window is α∈[1/4+O(1/m),1/2). Apply [Vinogradov's square-root prime equidistribution, as recalled by Tolev](https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/1274-27.pdf), with the fixed multiplier 1/sqrt(2). Each interval has asymptotic density one quarter.

Within the attainable even window, the valuations of s at any fixed finite list of odd primes are asymptotically independent. For fixed odd D, the joint read of m modulo D, α, and p in the unit residue classes modulo D is uniform. Here one uses the square-root prime exponential-sum estimate in a fixed arithmetic progression (see [Shubin's phase estimates](https://arxiv.org/pdf/2010.15216), Theorem 1 and its derivative-test proof; a fixed nonzero real multiplier on sqrt(p) changes only the fixed constants). Apply Weyl's criterion to sqrt(p/2)/D and the prime number theorem in the fixed progression. The number of residues m modulo q^e for which 2m²+m is a unit is q^e(1−2/q). Hence for each odd prime q and e≥1,
```
 Pr(q^e | s | attainable even window) → (q−2)/((q−1)q^e).
```
CRT gives the fixed-list independence. The sum of the probabilities for e=1 diverges over odd primes. By taking a finite list large enough before passing to the prime limit, the number of distinct odd divisors of s tends to infinity in probability in this window. In particular the number of even maximal slopes is typically unbounded, despite a single maximal slope having a unique gonal pencil. This statement is not a uniform Erdős–Kac theorem.

Direct shortest-vector counting agrees with the exact histogram at all widths for 18 test primes through 10,007. Even-scale counts use all slope residues, not a quotient by sign or inversion.

## Exact fourth-power symmetry on the two odd congruence classes

The shortest length is unchanged under slope sign and inversion, since the corresponding congruence lattices are related by coordinate reflection and exchange. In particular:
* At p≡3 mod 4, the fourth powers are the squares and each sign pair contains exactly one square. The width histogram on fourth powers is **exactly** the full width histogram at every p in this congruence class after normalization, not only asymptotically. It has exactly half the extremizers; the finite maximum is never lost.
* At p≡5 mod 8, the same argument on the squares applies again: −1 is a square but not a fourth power. The normalized histogram on fourth powers is exactly the one on squares, and each qualifying sign pair gives one fourth power. In the attainable even maximum, a divisor d gives two fourth-power maximizers if (m−d)/(m+d) is a square, and none otherwise. This condition is equivalently that m²−d² be a quadratic residue.

These exact sign reductions complement [Shannon's macroscopic power-residue law](https://github.com/eliottcassidy2000/math/blob/aadb680f7fba7effc47cc6a1b8c6f64e29f8984e/05-knowledge/results/shannon_flat_hodge_full_gonality_composite_horocycle_law_20261211.md). They do not assert exact equality for p≡1 mod 8, where −1 already belongs to the fourth powers.
