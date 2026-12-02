# Fixed-width corrections keep Chan–Pak bridges below a requested height

Builds on the [modularly complete eight-vertex cut core](../chanpak_modular_complete_protected_bridge_20261202/README.md). Inspired by the attached OpenAI paper *Euclidean geometry in the asymptotic spectrum of tensors*, pp. 71–72, where exact routing retains fixed-size position tags, including sentinels, rather than letting the payload select its own layout. The analogy used here is to **reserve a fixed-width correction before choosing the prefix**. No tensor price bound is used as a bound on Hamiltonian counts.

## A protected switch is local, not a required prefix

The core gives a +2 arc at
\[
 P(U)=37+71U+23\big(F(U)+(U\bmod2)\big),
\]
with a unique spanning cycle when the binary tail has a leading 1. Let a copy of 0010 appear anywhere after the leading bit and before at least one final digit. Toggle its outer two bits for A and swap its inner two for B. The distances between those two sets of sites are all 1 or 2, with equal inversion weight, so the mixed term vanishes. Both moves keep the final bit. Neither gain is zero: their differences in U are \(9\cdot2^j\) and \(2^{j+1}\), with j the number of digits after the motif. Since 23 divides neither difference and \(\gcd(23,71)=1\), the change in \(71U\) cannot be exactly canceled by the change in \(23F(U)\). The signs are allowed to depend on the surrounding tail. The original core arc continues to add two regardless of either move.

Thus almost all k-bit words are eligible for a protected cube, in the sense that the fraction lacking an eligible motif is at most \((15/16)^{\lfloor(k-2)/4\rfloor}\) by checking disjoint four-bit windows. That is a statement about **words**, not density of distinct heights. It lets us stop paying for the old fixed leading prefix in the height selector.

## Correct residues in a fixed width

Fix \(M=2^a m\), with m odd, and a residue class compatible with an odd height. Choose \(r\ge\max(1,a)\) so that \(2^r\equiv1\bmod m\). Starting from any positive prefix p, append 0010, r freely chosen digits, then \(1^r\). As in the previous modular construction, choose the free digits so that U has the desired residue modulo \(\gcd(23,m)\); appending the ones leaves U unchanged modulo m and sets \(U\equiv-1\bmod2^a\).

At each correction slot use **one of two blocks of the same length**, \(0^r1^r\) or \(1^{2r}\). Both preserve U modulo M and end in 1. The latter changes F by zero, the former by a fixed residue \(\delta\) with \(\delta\equiv2\bmod2^a,\ \delta\equiv1\bmod m\). Reserve \(M/\gcd(M,23\delta)-1\) slots in advance, including unused ones. Choose the number of active slots that corrects P's residue; the proof of the previous modular selector applies unchanged. This produces a correction word b of a width \(\ell=\ell_M\) **independent of p and of the desired residue**.

For a pure modulus \(2^a\), \(a\ge1\), there is a shorter bank. After \(1^a\), the s-th choice, for \(1\le s<a\), is \(0^s1^{a+1}\) versus \(0^{s+1}1^a\), both of width \(s+a+1\). Both reset U to −1 modulo \(2^a\) and their F increments differ by \(-2^s\). Thus these choices independently encode the a−1 even binary digits after subtracting the common baseline. This replaces exponentially many repeated unit corrections by \(O(a^2)\) reserved digits. It still changes absolute height and is not an all-height inverse.

## Choose the length budget to stay below the target

After the fixed-width word b append \(R\) ones, where R is a positive multiple of r. This last run changes neither the selected residue nor F. Set \(B=2^{\ell+R},\,E=2^\ell\) and \(T=71B+23E\). Thus U is between \(pB\) and \((p+1)B-1\). Splitting the inversion sum at the seam gives
\[
 F(U)=F(p)+F(b)+(E-1-\operatorname{rev}_\ell(b))p+c(p\bmod2),
\]
where c is one if the first digit of b is zero. Leading zeros of b do not affect its internal inversion sum. The digit bounds \(F(b)\le b<E\) and \(F(p)+c(p\bmod2)\le p\) give \(F(U)\le E(p+1)\). In particular, for every choice in the correction bank the same bounds hold:
\[
 60+71pB\ \le P(U)\ \le 60+T(p+1).
\]
Given a cap X, choose R so that \(B\asymp_M\sqrt X\), and put \(p=\lfloor(X-60)/T\rfloor-1\). For sufficiently large X this prefix is positive. Correct its residue in the fixed bank and append the planned ones. The result has the requested residue, the two protected gains and the literal +2 step, and
\[
 P(U)\le X,\qquad X-P(U)<2T+23Ep=O_M(\sqrt X).
\]
For both endpoints to stay under a cap, apply the selector with \(X-2\). Thus **arbitrary overshoot is replaced by a quantified shortfall**, even while prescribing a residue. In particular for fixed M the available relative slack tends to zero. The constant depends on M, and this does not allow taking M larger than the actual gap to force exact equality.

### A small bank with useful constants

If no residue other than oddness is required, reserve only 0010 followed by r≥1 ones and let \(S=2^r\). The formulas simplify to
\[
 U=(16p+3)S-1,\qquad
 P(U)=(1136S+253)p+23(F(p)+(p\bmod2))+213S+35.
\]
Choosing p from the upper envelope with coefficient \(1136S+276\) guarantees no overshoot. Choosing \(1136S\) within a factor of two of \(\sqrt{23X}\) makes the error less than \(\tfrac52\sqrt{23X}+276\) for large X; the exact bound from the envelope is \((1136S+276)+23p\). Testing a few nearby p values **against the exact formula**, not the bound, can improve the result. For cap \(1,000,000,001\), \(S=128\) and \(U=14,057,855\) give **999,995,329**, only 4,672 below the cap, with the same off-apex arc giving **999,995,331**. This is a certified below-target bridge, not a witness at the cap itself.

Replay: node replay.js checks all fixed-width residue choices in small moduli, larger capped examples, literal independence of the gains for the interior motif via the exact height polynomial, and the numerical certificate.
