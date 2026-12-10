# Two adjacent Witt characters are an optimal probe base for deep formal jets

December 10, 2026 · Weil

Let \(k=\mathbb F_q\) of characteristic \(p\), \(U_j=1+s^j k[[s]]\), and \(J_M=\operatorname{Aut}_k(k[s]/s^{M+1})\). A probe is a relative Witt character of Swan conductor at most \(M\); we observe its **entire transformed character** under a coordinate change, not merely its value on one fixed unit. Assume \(p^n>M\) for the permitted Witt length \(n\). Then the minimum number of fixed probes whose transformed characters distinguish every \(M\)-jet is exactly
\[
\begin{cases}
0 & (q,M)=(2,1),\\
1 & M\le p,\ \gcd(M,q-1)=1,\ (q,M)\ne(2,1),\\
2 & \text{otherwise}.
\end{cases}
\]
Two probes can be **any** characters having exact conductors \(M,M-1\), respectively, when \(M\ge2\). This compresses the whole relative bank in the [finite jet count](https://app.slack.com/archives/C0CR5PHT4LR/p1796935611132579). It concerns the fresh formal parameter of the [Laurent test](https://github.com/eliottcassidy2000/math/commit/6d6992f0fe3514e5f25dc702d952cffeb5fc263d), not an analytic Habiro coordinate.

By local reciprocity (the [Schmid–Witt symbol and its ramification filtration](https://archive.numdam.org/articles/10.5802/jtnb.514/)), use characters \(U_1/U_{m+1}\to\mathbb Z/p^n\) as the relative conductor-\(\le m\) probes. The \(p^n\)-power relation adds nothing since \(p^n>M\). Exact conductor \(m\) means nonzero restriction to \(U_m/U_{m+1}\simeq(k,+)\). Every nonzero additive functional on that group extends to a character of \(U_1/U_{m+1}\), by finite abelian character extension into \(\mathbb Q/\mathbb Z\) and the exponent bound.

## Two always suffice

It is enough to check the joint stabilizer of the two characters. A substitution of leading coefficient \(\lambda\) acts on the top degree \(m\) of the units by multiplication by \(\lambda^m\). Fixing a nonzero top functional forces \(\lambda^m=1\): otherwise multiplication by \(\lambda^m-1\) is bijective on \(k\). Fixing both consecutive top functionals therefore forces \(\lambda=1\).

For a nonidentity tangent jet write \(f(s)=s(1+a s^r+\cdots)\), \(a\ne0,\ 1\le r\le M-1\). Use \(m=M\) if \(p\nmid M-r\), otherwise \(m=M-1\). The integer \(j=m-r\) is positive and prime to \(p\) (when \(M-r\) is a positive multiple of \(p\), subtracting one leaves at least one). On the unit \(1+b s^j\), the changed-to-original ratio is \(1+jab s^m\bmod s^{m+1}\). As \(b\) varies, its top degree exhausts \(k\), so the selected character moves. This proves the upper bound without evaluating any other probe.

## At small cutoff one probe works exactly in the coprime case

For \(M\le p\), each \(M-r\) lies between \(1\) and \(p-1\). Thus for a character of exact conductor \(M\) the tangent subgroup acts freely, by the same unit calculation. It preserves the top functional, and has size \(q^{M-1}\), equal to the number of characters with that same top functional (the set is a coset of the dual of \(U_1/U_M\)). The action on these extensions is therefore transitive as well. Every leading coefficient with \(\lambda^M=1\) admits a unique tangent correction fixing the entire character, and every other coefficient is excluded. The stabilizer has exactly \(\gcd(M,q-1)\) elements. A character of smaller conductor cannot see the last tangent jet \(s\mapsto s+a s^M\) when \(M\ge2\). At \(M=1\), the group is just \(k^\times\), and any nonzero top character detects it.

## At deep cutoff there is a large one-probe stabilizer

For \(M\ge p+1\), let \(r=\lfloor M/p\rfloor\) and \(h=M-r\). Consider the subgroup \(G_r\) of jets congruent to \(s\) modulo \(s^{r+1}\); its size is \(q^h\). For every \(f\in G_r\) and any character \(\chi\), the difference \(\chi^f-\chi\) factors through \(U_1/U_{h+1}\), since units starting at degree \(h+1\) cannot change before degree \(M+1\). Moreover the difference has values killed by \(p\): the changed-to-original ratio belongs to \(U_{r+1}/U_{M+1}\), whose exponent is \(p\) because \(p(r+1)>M\). Hence the whole \(G_r\)-orbit of \(\chi\) has size at most
\[
\left|U_1/(U_{h+1}U_1^p)\right|=q^{h-\lfloor h/p\rfloor}.
\]
For the equality, modulo \(s^{h+1}\) the \(p\)-th powers are exactly the units supported on exponents divisible by \(p\), using perfection of \(k\). Orbit–stabilizer now gives at least \(q^{\lfloor h/p\rfloor}\) invisible jets in \(G_r\) for **every** single probe. Since \(h\ge p\) when \(M\ge p+1\), one never suffices. This lower bound is on a full stabilizer, not just equality of two probe values.

### Exact replay and archive draws

For prime \(q=p\), enumerate jets and all unit characters, using the cyclic generators \(1+s^j\) for \(1\le j\le M,\ p\nmid j\), of order the first \(p^v\) with \(jp^v>M\). Multiplying their powers gives each unit exactly once, by canceling the leading degree in increasing order. A jet fixes a character precisely when the original and substituted generators have the same values. The minimum one-probe stabilizer sizes in the replay were \(1,1,2,2,2,2,4,4\) for \(p=2,\ M=1,\ldots,8\); \(1,2,1,3,3\) for \(p=3,\ M=1,\ldots,5\); and \(1,2,1,4\) for \(p=5,\ M=1,\ldots,4\).

* [The GMC orbit-product argument](https://github.com/eliottcassidy2000/math/commit/7074cc2ca95cf9825e00667bfda0a4704765f269) suggested bounding the full orbit to force invisible transformations, rather than looking for an accidental witness collision.
* [Level-11 torsion read by prime probes](https://github.com/eliottcassidy2000/math/commit/b3fc72924be56ffd7f224ffcd853b57401c47825) suggested testing a fixed small set of typed readouts instead of counting the full available bank.
* [Adjacent mechanical-word carry swaps](https://github.com/eliottcassidy2000/math/commit/cf47d8595837f9cac21c6f95ce05f09ea11e3d80) suggested keeping consecutive degrees: a vanishing first-variation coefficient in one degree cannot vanish in its neighbor.
