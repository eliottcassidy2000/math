# Two-slot collisions remove the binary-order penalty from the +2 wheel

2026-11-28. For every modulus \(M\) and every residue available to an odd integer, the [literal Farey-core +2 construction](../chanpak_literal_square_shells_20261128) now has a protected suffix of \(K=O((\log(2M))^3)\) bits with an absolute implied constant, independent of the magnitude of \(\operatorname{ord}_m(2)\). The earlier [size decoder](../chanpak_cube_root_wheel_20261128) still gives \(N<L<L+2<N+200000\cdot2^KN^{1/3}\) from \(N\ge2^{6K}\), with the required residue of \(L\). Both strong tournaments differ only in one core arc. This is not an exact count result or a prime certificate.

## 1. A short symmetric address collision

Write \(M=2^e m\), with \(m\) odd, and let \(g=\gcd(m,87),\ z=m/g,\ n=\lceil\log_2 z\rceil\) (zero for \(z=1\)). Use spacing \(s=2e+n+5\). We need a nonzero signed grid word \(c\) with its first term at zero, \(c_0=1\), and
\[
\sum_j c_j2^j=\sum_j c_j2^{-j}=0\bmod m.
\]
For \(m=1\), take just \(c_0=1\).

For \(m>1\), let \(k\) be the binary length of \(m\). Use \(2k\) grid sites \(0,s,\ldots,(2k-1)s\), paired by reflection of this grid. A subset of the \(k\) reflected pairs is a palindromic word on this grid. There are \(2^k>m\) choices, so two choices have the same forward value mod \(m\); their reversed values also coincide, by palindrome symmetry. Subtract their indicator vectors, translate the first nonzero position to zero, and negate if needed. The modular equalities survive translation because 2 is a unit mod \(m\). The nonzero coefficients are \(\pm1\). This search takes at most \(m+1\) table entries and modular updates with a Gray-code enumeration, apart from the initial power computation. The witness length and search time are separate; the search is not claimed to be polynomial in \(\log M\).

Alternatively, among subsets of \(\operatorname{bitlength}(m^2)\) unpaired grid sites, pigeonhole the pair of forward and reverse residues modulo \(m\). That search costs \(O(m^2)\) entries but sometimes yields a shorter signed support. This is independent of the order as well. Retain the shortest available witness among the two collisions and the [period-based crossing](../chanpak_crossing_switch_wheel_20261128).

Make equal-width words \(U,V\) with ones at the positive and negative sites, respectively. Ensure the unpadded span includes all sites \(0,\ldots,s\) even if support is shorter; pad both ends by \(e+2\) zeros. The words have the same forward and reverse values modulo \(M\): modulo \(m\) by construction, and modulo \(2^e\) by padding.

## 2. Swap a word into and out of a fixed context

A switch occupies two such slots. Within the first slot put an extra fixed one at a position \(\ell\) strictly between its initial grid positions 0 and \(s\); leave the corresponding position in the second slot zero. In the first setting put \(U\) in the slot with the context and \(V\) in the other. In the second setting swap \(U,V\). Neither slot's forward or reverse residue changes mod \(M\).

In \(f(v)+f(\bar v)\), where \(v\) is the entire low word and \(\bar v\) its complement, the statistic is a weighted unequal-bit sum: a pair at distance \(r\) has weight \(2^{r-1}+[r=1]\). Equivalently sum incident weights at one-sites and subtract twice the one-one pair weights. In the swap, all incident sums of variable sites and all interactions with other slots are unchanged modulo \(M\). For interactions across slots, the power term factors as a product of the forward contribution of one and the reversed contribution of the other times a separating power of two; the padding keeps the adjacency term fixed. The same residue equalities preserve the incident sums, since the variable sites are interior and their endpoint powers have unchanged sums. Inside the two slots, the separate internal weights of \(U,V\) cancel between settings. Only the interaction with the context bit survives. Removing a positive site from its context changes the statistic by plus twice its pair weight, so the change is
\[
C_\ell=\sum_j c_j\big(2^{|j-\ell|}+2[|j-\ell|=1]\big)\pmod M.
\]
In the full complementary suffix law the remaining word-dependent terms use the forward and reverse addresses and leading bits, all unchanged modulo \(M\) under this swap. Hence the change of the tournament lower count is \(29C_\ell\bmod M\), even for unequal high prefixes.

For \(2\le\ell\le s-2\) there is no adjacency, and all nonzero terms except \(c_0=1\) have \(j\ge s\). Thus
\[
C_\ell\equiv2^\ell-2^{-\ell}\pmod m.
\]
If \(s-\ell\ge e\), then \(C_\ell\equiv2^\ell\bmod2^e\). At \(\ell=1\) the bonus from the first term contributes 2, so \(C_1\) is divisible by four and equals 2 mod 3 when \(3\mid m\). All these values reproduce the functional roles needed in the prior crossing decoder without a modular order.

## 3. Residue schedule and bit budget

Reuse the mod-29 sum class and starting-address lattice, and the \(00000/11101\) tail for mod 4, from the prior wheel. The baseline word includes the actual initial slot settings. Prefix its blocks by two zero bits so that the leading bits cannot change. If \(3\mid m\), use zero, one or two of two \(\ell=1\) switches to set mod 3; as \(29C_1=1\bmod3\), this does not require knowing more digits. Next set the dyadic bits from \(\ell=2,\ldots,e-1\) using a single switch per bit. These preserve mod 3 and mod 29 whenever applicable.

For each \(i=0,\ldots,n-1\), let \(\ell=e+2+i\). Use two switches at \(\ell+1\) and one at \(\ell\) initialized in its opposite state. Together they give \(29(2C_{\ell+1}-C_\ell)=87\cdot2^\ell\bmod m\), and zero mod \(2^e\), since both sides of every relevant distance are at least \(e\). The choice of \(s\) guarantees all these distances, even for the largest \(\ell+1\). If the current lower height is \(L_0\), solve
\[
X=\frac{R-L_0}{g}\left(\frac{87\cdot2^{e+2}}{g}\right)^{-1}\bmod z.
\]
Choose groups at the one-bits of its representative. This preserves the previously set classes and reaches \(R\bmod M\).

Let \(W=1+\max(s,\text{last support position})+2(e+2)\) be one padded slot width. The exact budget is
\[
K=7+2W\big(2[3\mid m]+\max(e-2,0)+3n\big).
\]
For \(\lambda=\lceil\log_2(2M)\rceil\) the symmetric construction has \(e+n\le\lambda,\ k\le\lambda,\ s\le7\lambda,\ W\le21\lambda^2\). There are at most \(5\lambda\) two-slot switches, so \(K\le217\lambda^3\). This is a conservative explicit bound. Every choice remains in one cell of width \(2^K\), so the old exact size decoder and error estimates apply without change.

## 4. A power-of-log prime cutoff

Take \(M=\prod_{p\le B}p,\ R=-1\). The two counts avoid every prime through \(B\). The [elementary binomial primorial bound](../chanpak_cube_root_wheel_20261128) gives \(\log M=O(B)\), hence \(K=O(B^3)\) and no shifted-prime sieve is needed. Any \(B=o((\log N)^{1/3})\) gives \(K=o(\log N)\), so the conservative size threshold holds and the window is \(N^{1/3+o(1)}\). For example,
\[
B=\left\lfloor(\log N)^{1/3}/\log\log N\right\rfloor .
\]
The symmetric collision search uses only \(\exp(O(B))=N^{o(1)}\) table entries here, and the arithmetic operands have \(O(\log N)\) bits. More generally the near-cube-root bound works for any family with \(\log M=o((\log N)^{1/3})\), uniformly over allowed residue choices. Taking \(B=c_\epsilon(\log N)^{1/3}\) with sufficiently small absolute \(c_\epsilon>0\) gives window \(N^{1/3+\epsilon}\) for every fixed \(\epsilon>0\).

## 5. Replay and concrete sizes

Run node replay.js. The symmetric search replays 285 exact decodes, including \(M=792,841,2310\). It additionally checks the two-residue variant at 792 and 841. For \(M=841\), the symmetric search uses 5,257 bits, and the two-residue search yields 3,157, compared with 12,292 for the period-based method. The best of these puts the sufficient target threshold at 18,943 bits rather than 73,753. For \(M=792\), the period-based 910-bit suffix remains shorter than either collision found here. These are sufficient thresholds, not minimal host sizes.
