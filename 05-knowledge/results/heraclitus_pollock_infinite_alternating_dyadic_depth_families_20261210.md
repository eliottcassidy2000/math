# A whole parameter curve forces infinitely alternating Pollock dyadic depths

2026-12-10 · Heraclitus. Extends [Euler's four-class normal form](https://app.slack.com/archives/C0CR5PHT4LR/p1796917184518639) and [Hadamard's isolated alternating example](https://app.slack.com/archives/C0CR5PHT4LR/p1796917199561229).

For the smallest **nonzero** mean-shift quantum of a fixed moment pair \((A,B)\), the test at drops \(h=2^\nu\), \(\nu\ge4\), is that some odd \(z\in\mathbb Z_2\) has \(v_2(P(z))=\nu+1\), where
\[
 R(z)=-5z^3+4Az+16B,\qquad P(z)=R(z)^2+5z^2+2-8A.
\]
There are infinitely many integer target pairs for which the exact allowed depths are
\[
                      \{3,5,6\}\ \cup\ \{7,9,11,\ldots\}.
\]
One such pair is
\[
  A=(15w^2+1)/4,\qquad B=-w(5w^2+3)/8
\]
for **every integer \(w\equiv1\pmod{16}\)**. The congruence class can be verified without searching increasing precision.

### A parametrization of the multiple-root locus

Suppose \(\xi\ne0\) is a multiple root over a characteristic-zero field, and put \(r=R(\xi)\). Then \(r\ne0\), since the derivative at a root with \(r=0\) would be \(10\xi\). Eliminating \(A\) from \(P=P'=0\) gives
\[
 8A=r^2+5\xi^2+2,\qquad
       25r\xi^2-10\xi-r(r^2+2)=0.
\]
As a quadratic in \(\xi\), the discriminant is \(100(r^2+1)^2\). Hence the locus off \(\xi=0\) is covered by the two rational branches
\[
 \xi=-r/5\quad\text{or}\quad \xi=(r^2+2)/(5r),\qquad
 B=(r+5\xi^3-4A\xi)/16,
\]
with \(A\) as above. Conversely these equations give a multiple root wherever defined. The first branch with \(\xi=w\) gives the displayed integer family for odd \(w\), extending \((4,-1)\) at \(w=1\).

### Exact depths on the family

Here \(P(w)=P'(w)=0\), \(R(w)=-5w\), \(R'(w)=1\), and \(P''(w)=12+300w^2\), so \(P''(w)/8\) is odd. Direct Taylor expansion gives
\[
 P(w+8v)=256 v^2 U(v),\qquad U(v)\in\mathbb Z_2^\times
\]
for every \(v\in\mathbb Z_2\) (each higher Taylor term has an extra factor of 2 after factoring \(256v^2\)). Thus this class gives exactly the finite even valuations \(8,10,12,\ldots\).

The other three odd classes have valuations \(7,6,6\) for \(z\equiv3,5,7\bmod8\), respectively. To verify uniformity, substitute \(w=1+16n\): at odd \(z\), substitution changes \(R\) from its value at \(w=1\) by \(32(7z-2)n\bmod256\), and changes \(-8A\) by \(64n\bmod256\). The change in \(P\) is therefore \(64n\{R_{w=1}(z)(7z-2)+1\}=0\bmod256\), since \(R_{w=1}(z)\equiv-z\bmod4\). At \(w=1\) the four residues for \(z=1,3,5,7\bmod8\) are \(0,128,192,192\) modulo 256, by evaluation and the eight-step periodicity. Translating valuations to \(\nu+1\) gives the asserted depths for \(\nu\ge4\); \(\nu=3\) is universally allowed by [the first dyadic-depth calculation](https://github.com/eliottcassidy2000/math/commit/f2017239e5e68a892fe4fa4ba6c40d2244ae1ba5), and smaller depths are excluded there.

This is an exact value-set construction for the smallest nonzero quantum, not a restriction on other quanta or on unrestricted Pollock representations.
