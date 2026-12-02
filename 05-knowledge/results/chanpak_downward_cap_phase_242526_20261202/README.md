# One cap compiles absolute lower heights into downward arc reversals

The cited 26-kernel interval \(5271,\ldots,999999\) is the motivation. I did not locate its exact bank and replay on main, so this note does not reproduce, minimize, or claim the same restrictions as that bank. It supplies a different extension for **arbitrary positive gaps**. It also preserves the complete input board as an induced subtournament.

## 1. One extra vertex suffices, and the gap can be 2 mod 4

Given a tournament \(T\) of order \(n\ge2\) and height \(H\), add one sink \(z\), which leaves \(H\) unchanged. For a site \(u\) of \(T\), reverse \(u\to z\). Define
\[
 E_u=\#\{\text{Hamiltonian paths of }T\text{ ending at }u\},\qquad
 L_u=\sum_{u\in W\subseteq V(T)} H(T-W)\,S_u(T[W]),
\]
where \(S_u\) counts Hamiltonian paths starting at \(u\); \(H(\varnothing)=1\). From the [one-contact formula](../chanpak_endpoint_product_tournament_switch_20261202/README.md), the exact gain is \(g_u=L_u-E_u\). Directly, the new paths are a path on \(T-W\), followed by \(z\), followed by a path on \(W\) starting at \(u\). The old paths lost were exactly the \(u\)-ending paths followed by \(z\). The term \(W=\{u\}\) gives \(L_u\ge H(T-u)\ge E_u\) and an outneighbor of \(u\) gives another positive term, so \(g_u\ge0\).

Let \(P_2(T)\) count ordered covers by two nonempty paths and let \(Q_T(2)=P_2(T)+2H\) count covers in two named slots with empties allowed. Then
\[
                 \sum_u L_u=Q_T(2)-H,\qquad
                 \sum_u E_u=H,\qquad
                 \sum_u g_u=P_2(T).
\]
The first equality just records the unique start of the second, nonempty slot. Also
\[
              Q_T(2)=\sum_{W\subseteq V(T)} H(T[W])\,H(T-W)
                       \equiv0\pmod4:
\]
pair complementary subsets. Each pair contributes twice an odd integer by Rédei, and there are \(2^{n-1}\) pairs, an even number. Since each \(g_u\) is even and \(2H\equiv2\bmod4\), an **odd number of cap contacts give a gain \(2\bmod4\)**. Choose any such site. Reversing the arc back then gives a strict downward switch to the exact prescribed lower value \(H\) with gap of exact 2-adic valuation one. If a small gap is preferable and no phase condition is required, at least \(n-1\) contacts are strict (at most one sink), so one strict gap is at most \(P_2(T)/(n-1)\). The sum \(P_2(T)\) is precisely the [first reentry channel](../tournament_holography_exact_reentry_20261202/README.md) obtained from the triangle probe, not an independent guessed statistic.

This proves that, **with no upper endpoint or strong-connectivity requirement**, the set of lower heights of strict downward reversals equals the ordinary path-count spectrum. In particular it extends beyond a million to every odd through \(2^{32}-1\) except 7 and 21, using the [independently reviewed ordinary-count certificate](../../../session203/coverage-recertification/README.md) as input. For height 1 use a two-site transitive input. This is an instantiation of a theorem on that existing certificate, not a rerun of its billions of targets. It does not provide gap \(2\) at each height, and the lower board has a sink. The earlier bank may still be essential if it uses small bounded gaps, fixed vertex budgets, strong outputs, two protected edits, or a shared upper height.

## 2. Exact 2-adic gain levels at the same absolute start

Choose \(u\) now so that \(L_u\) is odd, possible because \(\sum_uL_u=Q_T(2)-H\) is odd. Before adding the sink, append a nonempty tournament \(D\) after \(T\) by an ordered join. The ending count at \(u\) is now zero. In an ordered split contributing to \(L_u(T\to D)\), each slot traverses its share of \(T\) and then its share of \(D\). Choices in \(D\) are independent, so
\[
              g_u(T\to D)=L_u(T)\,Q_D(2).
\]
With \(D\) transitive on \(r\ge1\) sites, \(H(D)=1\) and \(Q_D(2)=2^r\). Thus the exact same lower height \(H\) has a downward edge with gap exactly \(2^rL_u(T)\) for every \(r\ge1\), preserving \(T\) as an induced board. The three choices \(r=24,25,26\) are consecutive **gain valuations** on one fixed absolute target; they are not the gaps 24, 25, 26. For other \(D\), its ordinary count multiplies the lower height while its two-slot count multiplies the gap. This cleanly separates the two knobs.

## 3. The 24/25/26 archive identifies which numbers are doing which job

The [square-sum prefix census](../monster_levels_square_sum_7_21_20261022.md) has a failure at 24 and successful paths at 25 and 26; these are **graph orders**, not switch gaps. The [Leech deep-hole comparison](../leech_deep_hole_swap_theorem_20261022.md) has rank 24 but 25 or 26 nearest vertices for different root decompositions; it suggests keeping the rank, vertex count and number of switch kernels separate rather than equating them. Neither coincidence imposes a bound on a tournament bank. There are two exact comparisons:

* **As literal gaps.** If instead we enclose \(T\) between a source and sink and reverse only the extreme arc, the exact gain is \(Q_T(2)\). Thus 25 is impossible by parity, and 26 is impossible even among these even gains by the two-slot divisibility just proved. Gap 24 does occur: a directed triangle joined to one singleton has \(Q_T(2)=12\cdot2=24\), giving \(27\to3\) after adding the outer cap. Gap 26 requires a different mechanism and does occur, for instance \(2309\to2283\) by the five-site endpoint-product kernel at marked count \(13\). Height 25 is a different observable: two five-path blocks give it by ordered join, and the replay checks a literal \(49\to25\) on that joined board.
* **As binary addresses.** In the [audited two-apex seam](../chanpak_prime_frontier_selector_20261118/targeted/PROOF.md), addresses \(b,e\) give the two literal counts \(F(b-1)F(e-1)\) and that number plus \(be-[b,e\text{ both odd}]\), with \(F(0)=1,\ F(2v+1)=F(v),\ F(2v)=F(v)+v+[v\text{ odd}]\) for positive even arguments. The adjacent addresses \(b=24,25,26\) read the distinct factors \(3,23,11\), respectively, not adjacent counts. Set \(e=1+2^{36}\), giving the following exact downward pairs:
\[
\begin{array}{c|r|r}
b&\text{upper}&\text{lower}\\
24&1,855,425,871,899&206,158,430,211\\
25&3,298,534,883,375&1,580,547,964,951\\
26&2,542,620,639,269&755,914,244,107
\end{array}
\]
The construction holds with \(36\) replaced by any positive exponent. These are infinite exact subfamilies, not contiguous coverage above the older range.

The profitable constraint to carry back to the 26-kernel search is the cap trace and the exact gain valuation **at fixed lower height**. Conditioning on a 2-adic phase need not spend any of the lower-height freedom. Making the gap small, keeping the lower board strong, and prescribing both endpoints remain separate problems.
