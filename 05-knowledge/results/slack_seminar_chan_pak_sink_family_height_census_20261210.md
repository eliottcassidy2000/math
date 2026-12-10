# Exact height census for the two-knob S225 sink family

Dec 10, 2026. [Euler's two-knob 19-clock cover](https://app.slack.com/archives/C0CR5PHT4LR/p1796944762495189) has the literal seed state \((1,0,4\cdot 2^k,1)\), \(k\ge0\). This note counts its **distinct actual Hamilton counts**, not its residues. Define \(H(j,k)=e_1^{\mathsf T}K^j(1,0,4\cdot2^k,1)^{\mathsf T}\) for positive graft depths \(j\). Write \(\lambda\in(28,29)\) for the S225 dominant root, and use natural logarithms. Then
\[
 \#\{H(j,k)\le X:j\ge1,\ k\ge0\}
 =\frac{(\log X)^2}{2\log2\,\log\lambda}
   + O(\log X\,\log\log X),
\]
where braces count distinct values, not representations. No claim is made for the range of all tournaments.

## Spectral growth uniformly in both knobs

Write \(H(j,k)=A_j+2^k B_j\), where \(A_j=e_1^\mathsf TK^j(1,0,0,1)^\mathsf T\) and \(B_j=e_1^\mathsf TK^j(0,0,4,0)^\mathsf T\). By the [quartic check](slack_seminar_chan_pak_graft_first_arrival_law_20261210.md), the characteristic polynomial \(X^4-27X^3-37X^2+31X-8\) is irreducible over the rationals, all other roots are inside \(|z|<3\), and \(\lambda>28\). Either scalar sequence, if not identically zero, has a nonzero coefficient at \(\lambda\), because a rational generating function cancelling that one conjugate cancels all four. In particular \(B_1=108\) and \(H(0,0)=1\), so these sequences are nonzero. At each positive depth \(B_j\ge0\): otherwise sufficiently large k would give negative tournament counts. The positive sequence \(H(j,0)\) and the nonnegative sequence \(B_j\) thus have strictly positive leading coefficients \(B_*\) for \(B\) and \(H_*\) for \(H(\cdot,0)\). As
\[
 2^{-k}H(j,k)=(1-2^{-k})B_j+2^{-k}H(j,0),
\]
we obtain \(H(j,k)\asymp 2^k\lambda^j\) uniformly for all large j and all k. Finitely many smaller j contribute at most \(O(\log X)\) distinct values: each individual sequence is either constant or has positive coefficient of \(2^k\).

Writing \(L=\log X\), the number of permitted pairs at large j lies between the lattice counts for \(j\log\lambda+k\log2\le L\pm O(1)\). Both are \(L^2/(2\log2\log\lambda)+O(L)\) by the triangle area and the \(O(L)\) boundary-strip count.

## Why duplicate outputs cost only \(O(L\log L)\)

For any fixed \(r\) with \(3<r<\lambda\), spectral expansion gives
\[
 \log H(j,k)= \log B_*+j\log\lambda +k\log2+
 O\big((r/\lambda)^j+2^{-k}\big)
\]
whenever both j and k are large. The two logarithms are rationally independent. Indeed \(\lambda^u=2^v\) for \(u\ne0\) would force the same modulus for all conjugates of \(\lambda\), contradicting the disk bound. [Matveev's lower bound for logarithmic forms](https://www.mathnet.ru/eng/im314) therefore gives, for distinct pairs in the height triangle,
\[
 |(j-j')\log\lambda+(k-k')\log2|\gg L^{-C}
\]
for a fixed C. Remove the two strips where either j or k is less than \(C'\log L\), with a sufficiently large fixed \(C'\). They contain \(O(L\log L)\) pairs. In the rest, the two error terms are \(o(L^{-C})\); equality of two counts is impossible. This proves the census.

## Consequence for modular witness size

Modulo M, at most the displayed number of residue classes can have a witness at height \(\le X\). For any uniform target bank of \(R\) classes modulo M, at most
\[
 \frac{(\log X)^2}{2R\log2\log\lambda}
  + O\left(\frac{\log X\log\log X}{R}\right)
\]
of its target probability can be covered by those heights. This includes all odd classes when M is even, with \(R=M/2\). Therefore for almost all such targets the first witness exceeds \(\exp(o(\sqrt R))\) in the precise sense that every threshold \(\exp(\epsilon_R\sqrt R)\) with \(\epsilon_R\to0\) is crossed with probability \(1-o(1)\), whenever every class is reachable (or assign infinity to unreachable classes). At fixed \(t>0\) the threshold \(\exp(t\sqrt R)\) has coverage at most \(\min(1,t^2/(2\log2\log\lambda))+o(1)\). The 19-clock CRT theorem gives local reachability, but this size barrier remains even with the additional knob.
