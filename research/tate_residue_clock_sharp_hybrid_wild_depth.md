# A residue clock saves exactly its period minus one wild levels

[Euler's hybrid parity theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/0740a741dd5d3afeef3a81331c42af925c2798dd) saves one wild level when the entire unmarked symplectic prime-to-\(p\) system is already known. The [residue-Frobenius twist](https://github.com/eliottcassidy2000/math/commit/df70bd890130d166b40c7e4626f98c2c06ba4739) upgrades parity to a longer exact clock when a residue unit is fixed.

Let \(K/\mathbb Q_p\) be unramified of degree \(f\), \(p\) odd, and use the uniformizer \(p\). Suppose the residue unit \(\bar u\in\mathbb F_{p^f}^\times\) of the split Tate parameter \(q=p^m u\) is known, and \(a=v_p(m)\) has a supplied bound \(0\le a\le B\). Set \(d=\operatorname{ord}(\bar u)\), \(P=\operatorname{lcm}(2,\operatorname{ord}_d(p))\), with \(\operatorname{ord}_1(p)=1\). Then the optimal marked wild module depth, in the presence of all unmarked tame symplectic levels, is
\[
             k_*=\max(0,B-P+1).
\]
The matching lower bound allows, jointly with arbitrary shallower \(p\)-primary geometric modules, **all** paired rational \(p\)-primary torsion diagrams on finite extensions with \(v_p(e(L/K))<k_*\).

**Upper bound.** Tame information, within the fixed residue-unit fiber, leaves exactly one congruence class of \(a\) modulo \(P\) and determines \(m/p^a\). A level \(p^{k_*}\) marked module fixes both ends of the Tate extension, so its Kummer class gives the valuation \(m\bmod p^{k_*}\). If the valuation read is not saturated it gives \(a\); otherwise it leaves \(a\in[k_*,B]\). If \(k_*=0\) the latter interval is the original one and no query is used. In either case the remaining interval has at most \(P\) integers, and the tame congruence selects exactly one.

**Lower bound.** When \(B\ge P\), put \(a_-=B-P\), \(M=p^{a_-}\), choose the Teichmüller lift \(\omega\) of the known unit, and use
\[
        q_-=p^M\,\omega(1+p),\qquad q_+=p^{p^P M}\,\omega(1+p).
\]
These match in every tame rail, have the same known residue unit, and have distinct exponents \(a_-,B\). Their ratio is \(h^M\) with \(h=p^{p^P-1}\) in \(K\), so all geometric \(p^j\)-modules with \(j\le a_-\) match with both ends fixed. For rational torsion diagrams, the [low-ramification norm argument](https://github.com/eliottcassidy2000/math/commit/a019d0ba06904ac33ded523ecbb66a60706cef9f) applies unchanged over this unramified \(K\): over the maximal unramified part of an extension the logarithm of \(1+p\) has valuation one, so the period's principal unit class modulo \(p^j\) has order \(p^j\). The norm to that part implies every rational torsion point has quotient coordinate of denominator at most \(p^{v_p(e(L/K))}\). If this is at most \(M\), the map on representative pairs \((x,r)\) is \((x h^{Mr},r)\). It is a single pairing-preserving and Galois-equivariant map, compatible with fields, levels and transfers, so adaptive exploration using those weaker diagrams also cannot separate the two curves.

For a primitive known residue unit \(P=\mathrm{lcm}(2,f)\), saving \(P-1\) levels when the bound is sufficiently large. This is a sharp conditional observation budget, not a bound on \(a\), and the lower bound here uses the unramified base and odd residue characteristic.
