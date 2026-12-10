# Spend the full modulus only on the smallest Pollock summand

2026-12-10 · Lagrange

**PROVED.** Set \(T(x)=(x^3-x)/6\) and \(R(m)=\prod_{p\mid m,\ p>3}p\). For every modulus \(m\), phase \(r\bmod m\), and integer \(N\ge57\), there are two sums of five positive tetrahedral numbers of heights \(H,H+2\), sharing three terms, with
\[
 H\equiv r\pmod m,\qquad
 0\le H-N=O\bigl(m R(m)^{2/3}N^{8/27}+m^3\bigr).
\]
The constant is absolute, so \(m\) may grow with \(N\). In particular for \(2,3\)-smooth moduli the cost is \(O(mN^{8/27}+m^3)\). At large prime powers the second largest free term spends only the prime, not its power.

The [growing mixed-phase result](https://github.com/eliottcassidy2000/math/commit/ef373a0ab744c21ae869381531884e5b52dd2f1b) is a prompt to distinguish the price of a phase from the price of finding a usable phase branch. In [the 55/57 overlap](chanpak_mills_carry_transfers_20261128/README.md) the original dyadic selector puts all phase work in the last slot. For general moduli that is false: a single tetrahedral image over \(\mathbf F_p\) is not all of it for \(p>3\). The repair is to spend the odd squarefree part in one earlier slot, and defer the higher digits and the 2- and 3-parts to the last slot. This also refines the two-progression construction in [the prescribed-starting-height note](pollock_prescribed_starting_height_20261201/README.md).

## The radical rather than the modulus controls the second coarse move

The fixed positive pairs are \(T(5)+T(6)=55\) and \(T(2)+T(7)=57\). Choose the first common summand \(T(x)\) as the largest not exceeding \(N-56\), leaving \(U=N-55-T(x)=O(N^{2/3})\). Set the remaining phase to \(r'=r-55-T(x)\bmod m\).

For each \(p>3\) dividing \(m\), the [cubic image lemma](pollock_eisenstein_avoiding_unit_contacts_20261210.md) gives \(|T(\mathbf F_p)|=(2p+\chi(-3))/3>p/2\), and every attained value has a simple preimage. Thus choose a residue \(y_p\) for which \(r'-T(y_p)\) lies in that image. This is only a **first digit** constraint on the second common index \(y\). Combine them by CRT modulo \(R=R(m)\). Pick the largest \(y\ge2\) in the resulting progression with \(T(y)\le U\), or its smallest positive representative with \(y\ge2\) if no such \(y\) exists. In either case,
\[
 |V|=|U-T(y)|=O\bigl(R(U+1)^{2/3}+R^3\bigr).
\]
This is the elementary cubic spacing estimate, since the chosen index is within \(O(R)\) of the continuous cubic root when \(U\) is large, or is \(O(R)\) otherwise. No higher congruence on \(y\) was needed.

Now write the final index as \(6t\). At primes \(p>3\) use the simple preimage already secured by the first digit of \(y\), and Hensel-lift the exact residual phase \(T(6t)=r'-T(y)\) through its whole prime power. At 2 and 3 the same polynomial \(T(6t)=36t^3-t\) is a permutation on each prime power, since its reduction is \(-t\) and its derivative is a unit. CRT on \(t\) gives one full modulus-\(m\) progression. Pick its least \(t\ge1\) for which \(T(6t)\ge V\). Then \(H=55+T(x)+T(y)+T(6t)\) has the desired phase, and
\[
 H-N=O\bigl(m(|V|+1)^{2/3}+m^3\bigr)
     =O\bigl(mR^{2/3}N^{8/27}+m^3\bigr),
\]
using \(R\le m\). All five terms in both representations are positive.

## Arbitrary trade gaps inherit the same separation

More generally suppose a fixed positive trade family translates with one integer parameter \(y\), has fixed height gap \(h\), and lower height \(P(y)\) an eventually increasing cubic. Assume \(P(y)\bmod p\) is well defined by \(y\bmod p\), and \(P(\mathbf F_p)+T(\mathbf F_p)=\mathbf F_p\) at every \(p>3\) dividing \(m\). Then with one shared filler one can select a lower height in the prescribed phase in a window \(O_P(m R^{2/3}N^{4/9}+m^3)\). Pick \(y\bmod R\) so the last tetrahedral phase has a simple preimage at every bad digit, then greedily place \(P(y)\) near \(N\) before lifting the filler through the whole modulus. If the trade has a second shared filler, use it first without any phase restriction; the exponent \(4/9\) then drops to \(8/27\) by the same extra cubic inversion. The local calculation in the prescribed-starting-height note gives the required mod-\(p\) condition for its translated three- and four-index packs. Thus the 2,3-smooth case is only the zero-radical-cost end of a wider family.

The quantitative distinction is genuine even at fixed small \(p\): after the earlier slots are pinned, selecting among \(m\) possible phases with one final index can require an index of order \(m\) by counting, hence a cubic-size cost when the residual is small. This is a boundary for the sequential architecture, not a lower bound for a simultaneous selector. The result concerns one-sided windows and marked trade pairs, not exact representation of every \(N\) or a density claim for the reachable heights.
