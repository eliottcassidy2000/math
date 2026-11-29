# Four consecutive odd counts on the same two backgrounds

**PROVED.** The shared 29–29 edge produces midpoint changes of exactly four with a signed one-arc gain of two held fixed. Both backgrounds use the same wing addresses, order and marked apex-to-wing arc. Allowing every binary depth leads to an exact small inverse for any prescribed midpoint. At the exponent-61 perfect number it excludes all apex-incident arc choices on the two shared-edge cores with arbitrary independently oriented transitive flanks.

Take the two [identical external profiles](PORTS.md) whose respective absolute counts are 91 and 95. For either profile \((h,f,P,Q,S,T,K)\), all choices of the two transitive flank addresses obey
\[
 H(X,Y)=K+h(g(X)+g(Y)-2)+(fY+Q)X+P Y+T\pi(X)+S\pi(Y),
\]
with \(h=29,f=320,\pi(x)=x\bmod2\). Thus switching the 29-path core with its prescribed contact row shifts the whole chart by four. Toggle the lowest bit in the left wing. With \(X=2z\), the gain is \(320Y+Q+T-29(z+\pi(z))\). For \(Q=93,T=9\) choose \(Y\equiv16\pmod{29}\) for gain \(+2\), or \(Y\equiv12\pmod{29}\) for gain \(-2\). In either case the required \(z+\pi(z)\) is a positive even integer \(n_0\). Both \(z=n_0-1\) and \(z=n_0\) work. At \(Y=16,X=358\) and its toggle to 359, the complete window is
\[
 1876241,\quad1876243,\quad1876245,\quad1876247.
\]
The two lower values differ by that one arc, as do the two upper values. The same construction works at every positive width address in the indicated progression. A smaller 19-site example uses the reciprocal profiles \(Q=198,T=20\), right address 4, and the bit toggle \(405\leftrightarrow407\) on the left. It gives \(603189,603191,603193,603195\). With zero-based labels in ordinal order and the apex last, the only changed physical arc within each pair is between sites 7 and 18. Literal endpoint subset DP on the four full 19-site tournaments gives respectively 603191 and 603189 on core 43, and 603195 and 603193 on core 50, in address order 405 then 407.

## A carry recovers the large prefix from the absolute target

**PROVED.** Fix either underlying core of height 29, any of its 64 apex masks, any nonnegative integer addresses \(X,Y\), and any physical left-wing bit toggle at position \(m\ge1\). Write its bit-zero endpoint as \(X=2Mz+v\), with \(M=2^m\), \(0\le v<M\). Let \(w\) be the reversal of the lowest \(m\) binary digits of \(v\) padded with zeros. Set \(A=fY+Q\). The digit identity
\[
 g(ML+v)=g(L)+g(v)-1+L(M-1-w)+\pi(L)(1-\pi(w))
\]
follows by successively removing the low bits in the defining recurrence for \(g\); it is the [earlier arbitrary-suffix identity](../chanpak_movable_exact_windows_20261114/MOVABLE_TRIPLES.md). Subtract it at \(L=2z+1\) and \(2z\). A requested signed gain \(d=\pm2\) is equivalent to
\[
 h(z+\pi(z))=MA-d+h(M-w-\pi(w)).
\]
This is where the gain constrains the *digits of the midpoint*. Substituting the same equality back into the bit-zero height removes its nominal leading dependence on both wing addresses:
\[
\begin{split}
 H_0={}&2hz^2+2z\{h\pi(z)+d+h(\pi(w)-1)\}
 +h\{g(z)+z+\pi(z)+g(v)+g(Y)-3\}\\
 &+ A v+P Y+T\pi(v)+S\pi(Y)+K .
\end{split}
\]
If \(A=0\), then \(Y=0\) and \(Q=0\), so the apex beats all six core sites, \(T=0\), and the difference is a multiple of 29. For \(A>0\), the gain bounds \(MA\le29(z+1)+2\le31(z+1)\). Hence \(v<M\le31(z+1)\), \(A v\le31(z+1)\), \(Y\le z+1\), and \(PY\le fY\le31(z+1)\). Use \(1\le g(s)\le s+1\), \(K\le f+h\), and \(S,T\le29\) in the displayed expression to obtain the uniform bound
\[
                |H_0-58z^2|\le1600(z+1).
\]
At \(m=0\) use \(d=A+T-h(z+\pi(z))\) and \(H_0=K+h(g(z)+z+\pi(z)+g(Y)-2)+2Az+PY+S\pi(Y)\); the same bound follows directly.

For desired even midpoint \(E\), take \(H_0=E-d/2\). The prefix \(z\) is within 60 of \(\lfloor\sqrt{H_0/58}\rfloor\). For positive \(z\) divide the bound by \(58(z+\sqrt{H_0/58})\); at zero use \(H_0\le1600\). Each prefix permits at most logarithmically many bit positions by the bound on \(M\). For fixed \(M,z\), the inequality
\[
 d+h(z+\pi(z)-M)\le M(fY+Q)\le d+h(z+\pi(z))
\]
puts \(Y\) in an interval of width \(29/320<1\). Then \(w+\pi(w)=(MA-d)/h+M-z-\pi(z)\) gives at most two possible \(w\). Reverse its bits to recover \(v\) and evaluate the count exactly. This is \(O(\log E)\) candidate addresses at fixed profile; the elementary integer work per candidate includes a binary digit evaluation. The lowest bit has just one possible \(Y\) at fixed \(z\). Swapping \(P,Q\) and \(S,T\) tests right-wing toggles as well. The prescribed absolute height can therefore be tested with no cutoff on either wing or on the location of the flipped arc.

## Exhausting the contacts at exponent 61

**FINITE-EXACT plus the all-width bound.** Test the 128 masks across both six-site cores, both sides, both gain signs and every bit position by the preceding theorem. The target is missed. It is also possible to flip an apex arc to one of the six old sites. Increasing the corresponding contact mask by one bit increases \(P\) strictly and decreases \(Q\) strictly, because a single site can stand at the required end of a path of a full two-path cover. The other two exterior coefficients \(h,f\) agree. At fixed parity the gain therefore prescribes a linear Diophantine equation in \(X,Y\). The solutions in nonnegative addresses form integer rays with positive steps in both coordinates. The separated height intervals of the [positive-wing inverse](../metagraph_interacting_blocks_20261129/NEUTRAL-FLIP.md) still hold with zero starting addresses. This checks the remaining 384 unordered apex-mask pairs, again with no hits. These two cases exhaust every physical arc incident to the added apex. Moves between old sites or inside a wing are different families.

Run `python3 -B ports_carries.py` here. The script contains positive controls at binary depths 0, 1, 3 and 9 and for an interior contact change. An unrecorded region of heights is never used as the stopping criterion.
