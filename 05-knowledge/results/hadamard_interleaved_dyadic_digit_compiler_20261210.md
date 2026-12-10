# A physical binary digit compiler for mixed-modulus tournament witnesses

December 10, 2026.

**Theorem.** For \(M=2^a m\) with \(m\) odd, every admissible residue (odd at 2, unrestricted at odd primes) has a literal strong-tournament witness on \(O((a+1)^2\log(2m))\) vertices. This replaces the exponential-in-\(a\) calibration in [the mixed-modulus construction](hadamard_interleaved_mixed_moduli_20261210.md), without changing its odd-word stage. It does not prescribe the absolute count.

The literal two-singleton graft followed by a transitive suffix of length \(t\) acts on the marked pair by
\[
 L_t(D,U)=(D+2U,\ 2^{t+1}(D+U)).
\]
Suppose the target already matches \(D\bmod2^i\), \(D\) is odd, and \(2^i\mid U\), with \(i\ge3\). Apply either \(L_{i-2}\) or \(L_{i-1}\), then on both branches apply \(L_i\). The two resulting first coordinates are
\[
 D+2U+2^i(D+U),\qquad D+2U+2^{i+1}(D+U).
\]
Both preserve the first \(i\) bits. Their difference has exact valuation \(i\), because \(D+U\) is odd. The prescribed bit therefore chooses the first letter. The second letter not only reads the bit but guarantees \(2^{i+1}\mid U_{\rm new}\), allowing the next step. At step \(i\) the two letters use \(O(i)\) vertices.

To start, Hardy's four prefix states \(v,Fv,Cv,CFv\) give \(D=1,3,5,7\bmod8\) in that order. Choose the correct branch, and append three ordered sinks, which clear \(U\bmod8\) without changing \(D\). When \(a<3\), use a consistent extension modulo 8. All four prefixes are primitive at odd primes by the exceptional-prime calculation in the earlier proof, and \(\det L_t=-2^{t+1}\), so the compiler never destroys odd primitivity.

At the end, \(D\) has the desired dyadic residue and \(U\equiv0\bmod2^a\). The odd-word stage of the earlier proof applies unchanged from this **actual** calibrated pair. It uses \(O((a+1)\log(2m))\) positive letters of suffix lengths \(a,a+1\), preserves the dyadic residue, and meets the prescribed odd part. The strong final singleton completion reads \(D+U\). The dyadic calibration costs \(O(a^2)\) vertices and the odd-word stage costs \(O((a+1)^2\log(2m))\), proving the bound.

The marked pair separates write from read: one suffix stores a bit without touching the prescribed scalar bits, and the next move reads it and resets the interface at the next rank. The [companion replay](hadamard_interleaved_dyadic_digit_compiler_20261210.js) checks 8,188 exact dyadic targets through \(2^{13}\), with odd primitivity at \(3,5,7,11,13\).
