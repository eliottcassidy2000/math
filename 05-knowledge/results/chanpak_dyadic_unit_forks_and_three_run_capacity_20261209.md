# Chan–Pak: an actual +2 fork in every dyadic residue, and a three-run capacity obstruction

The [previous cube experiment](square_sum_odd_sheet_seam_and_chanpak_cube_selector_20261209.md) prescribed a signed contrast but did not select a baseline. The [two-apex shield](unit_shields_wheel_followup_20261116/apex/SHIELD.md) prescribed a single-arc gap of two but did not position it at a given modular address. The four pumps below do both, on actual strong tournaments.

**Theorem.** For every odd residue \(r\bmod 2^k\), there are arbitrarily large strong tournaments with counts \(H,H+2\), differing by a single arc, such that \(H\equiv r\bmod 2^k\). Thus one also gets the two physical directions separately: relative to a prescribed source residue, a \(+2\) or a \(-2\) edit is available. This is an existence assertion in each residue, not a common three-board fork or an exact-height result.

## Four words suffice, with integral absolute heights

Use a forward transitive spine and two apices \(A,B\), and label a spine site by \(2a+b\) where \(a,b\) say which apices beat it. Let \(u0^t v\) be the contact tape, \(t\ge1\). The lower side of the mutual-apex flip has
\[
H(t)=a_3\,3^t+a_2\,2^t+c
\]
on each row:

| \(u\) | \(v\) | Lower mutual orientation | \(a_3\) | \(a_2\) | \(c\) | Lower mod 16, \(t\) even / odd, \(t\ge4\) |
|---|---|---|---:|---:|---:|---:|
| 31 | 1312 | \(B\to A\) | 54 | 181 | −1 | 5 / 1 |
| 31 | 12211312 | \(B\to A\) | 3450 | 9503 | 969 | 3 / 7 |
| 13 | 32 | \(A\to B\) | 6 | 20 | −9 | 13 / 9 |
| 1301 | 1122 | \(B\to A\) | 682 | 489 | −15 | 11 / 15 |

In all rows the other side is exactly \(H(t)+2\). For replay, the initial three ordered pairs (lower, upper) are
- (523,525), (1209,1211), (2905,2907);
- (30325,30327), (70031,70033), (170143,170145);
- (49,51), (125,127), (313,315);
- (3009,3011), (8079,8081), (22311,22313).

Here is why those checks give the formula at **all** lengths. With an ordered placement of the two apices in a path, the spine vertices form three increasing runs. Fix the assignments of all sites outside the guard to those runs. For each subset \(J\) of runs occupied by at least one guard vertex, legality depends only on \(J\), not on how the \(t\) guard vertices are distributed over \(J\): first or last contacts landing in the guard all see the very same letter. The number of assignments onto that prescribed \(J\) is \(\sum_{I\subseteq J}(-1)^{|J|-|I|}|I|^t\). For \(t\ge1\) this proves the three-term formula for both orientations, and the first three values determine it. The finite values above were also checked by the separate subset recurrence \(D(S,v)=\sum_{u\to v,u\in S-v}D(S-v,u)\), with singleton value one. Both orientations are strong at \(t=1\) in all four rows, checked by directed reachability; replacing the guard vertex by a nonempty transitive module with its same exterior contacts preserves strong connectivity. The argument with occupied runs generalizes to \(j\) fixed apices: any constant-contact guard produces a linear combination of \(1^t,\ldots,(j+1)^t\), even if there is arbitrary fixed wiring among the apices.

## The clock lifts a bit without disturbing the physical flip

Every \(a_3\) in the table satisfies \(v_2(a_3)=1\). Fix a row and the parity \(e\in\{0,1\}\) of \(t\). Once \(t\ge k\), the binary term is zero modulo \(2^k\), so the address is
\[
c+a_3\,3^e9^j,\quad t=e+2j.
\]
For \(k\ge4\), as \(j\) runs modulo \(2^{k-4}\), this runs bijectively over the \(2^{k-4}\) residues in its indicated class modulo 16. Indeed \(v_2(9^d-1)=3+v_2(d)\) for \(d>0\), by difference of squares (and odd sums at the base), and multiplication by \(a_3\) adds one. Lower moduli follow by reduction. Adding a sufficiently large multiple of the \(j\)-period keeps the desired address and makes \(t\ge k\), or arbitrarily large. For example, the second row at \(t=7\) gives \(8{,}762{,}503\to8{,}762{,}505\), reading \(7\to9\bmod128\).

There is a simultaneous ternary coordinate. Fix the parity of \(t\), let \(s=v_3(a_2)\), and require \(t\ge\ell\). Then modulo \(3^\ell\) the address is \(c+a_2 2^e4^j\). By \(v_3(4^d-1)=1+v_3(d)\) this covers exactly the residues with that base value modulo \(3^{\min(\ell,s+1)}\). The \(j\)-periods in the two coordinates are coprime, so every pair of refinements over the indicated base cells occurs simultaneously. Explicitly the four rows, in even/odd order, have bases \(0/1\bmod3\), \(2/1\bmod3\), \(2/1\bmod3\), and \(6/0\bmod9\). This is a genuine binary/ternary carry separation on the **same** single-arc edit; it does not claim all base CRT cells. One exponent coordinate controls both after the initial cell is selected.

## What has to change before this can give an exact selector

A finite menu of positive-\(a_3\) pumps is exponentially sparse in guard length: it gives only \(O(\log X)\) absolute heights up to \(X\), regardless of its coverage in every inverse-limit binary window. In fact at dyadic precision \(k\), a given row and parity may require \(t\) of order \(2^{k-4}\), whereas heights of order \(2^k\) require \(t=O(k)\). One cannot round this exponent and keep the address.

There is a slightly wider capacity obstruction. Suppose a fixed pattern of marked exterior assignments places a named anchor both before and after a bank of \(t\) spine sites in **each** of the three path runs. Once the apices' order and this assignment are fixed and legal, each bank site can be placed independently in any of the three runs. The boundary contacts are made by the anchors and are unchanged. Every resulting tournament thus has at least \(3^t\) Hamiltonian paths, regardless of the bank contacts. If a proposed exact-height selector has at most one programmable bit per bank site (and a bounded finite menu of exterior patterns), the total number of available heights \(\le X\), over all widths, is \(O(X^{\log_3 2})\): only \(t\le \log_3 X\) can occur and at most \(O(2^t)\) boards occur at width \(t\). Even polynomially many exterior patterns leave density zero. This holds for nonconstant bank words, not just repeated guards.

So the next search should keep the marked aperture at each run: either let both contact bits vary, or prevent the **same** path configuration from opening three runs across almost all the free sites. The latter would lower the growth budget instead of trying to subtract extra positive paths after counting them. No absolute selector, and no proof of [Chan–Pak](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17), is claimed.
