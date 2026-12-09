# One genuine square-sum path: exact length plus both ordinary and alternating histograms

Combine [Shannon's signed simple linkage](slack_seminar_square_sum_signed_simple_linkage_20261209.md), [Euler's signed residue clock](https://app.slack.com/archives/C0CR5PHT4LR/p1796859469783139), and the [zero-class trunk for ordinary histograms](slack_seminar_square_sum_exact_length_and_histogram_20261209.md). The missing compatibility is that a neutral signed move need not be neutral for ordinary counts. The construction below makes it neutral for both.

Fix an even root modulus M and a coefficient modulus d divisible by 2M. On a genuine square-sum path let c be the ordinary root histogram and z the alternating histogram, beginning with + at the first edge; both are read mod d. For prescribed exact length \(\ell\), put \(\kappa=\ell\bmod2\). The compatibility conditions for endpoints x,y are
\[
 \sum c_r\equiv\ell\bmod d,\qquad
 \sum z_r\equiv\kappa\bmod d,\qquad c_r\equiv z_r\bmod2\quad(\text{each }r),
 \qquad
 \sum r^2z_r\equiv x-(-1)^\kappa y\bmod2M.
\]
**Theorem.** These are sufficient, simultaneously on vertex-disjoint paths for prescribed disjoint endpoint pairs, provided each \(\ell_i\) exceeds a fixed \(L_{M,d}\) and \(|Z|+\sum_i\ell_i\le c_{M,d}\sqrt N\). All edges are genuine. In particular this is a joint readout of the same exact-length paths, not separate solutions for the two histograms.

## Both marks can survive an exact-height change

For core sites in \([1,N/2]\), use Shannon's four-reflection packet with roots \(s,s+A,s+A+h,s+h\), \(M\mid A\). It shifts by \(-2Ah\) (reverse it for \(+2Ah\)), has even length and zero signed count, but its ordinary increment is \(2(e_r+e_{r+h})\) if \(s\equiv r\bmod M\). Fix r and an h for a chosen macro packet. Replace it by \(q=d/2\) packets with the same h and the same class of s, so the ordinary increment is now zero mod d. To keep the exact height shift, split the signed multiplier \(a=A/M\) into q nonzero signed multipliers.

Here are details ensuring that replacement introduces no repeated physical vertex. Use the original monotone macro skeleton between the chosen same-class ports from Shannon's bounded-hop construction. If \(a\ge q\), subdivide the step monotonically into q positive integer pieces; each is at most a. Those subdivisions are disjoint across the original steps. For \(1\le a<q\), take q−1 equal steps of signed multiplier \(\pm B\), with \(B>a\), then the nonzero signed last multiplier that lands at the original endpoint. Choose the detour direction with at least \(N/5\) of core headroom. Its intermediate skeleton sites are distinct and avoid the two endpoints, since each is at a nonzero multiple of B and the original displacement uses a multiplier \(a<B\). The original macro skeleton and all other replacement skeletons have only \(O_{M,d}(1)\) sites. A bounded set of sufficiently many candidate integers B lets us avoid all of them: for each forbidden site and each intermediate step index at most one B causes a hit. The resulting detour has size \(O_{M,d}(h)=O_{M,d}(\sqrt N)\), so stays in the core for large N. Precompute all monotone subdivisions first and then the bounded detours. The new A values for small steps are bounded in terms of M,d, and the old bound on h is unchanged.

Now lift every four-step move from its fixed skeleton endpoints. Shannon's strictly monotone intermediate height formulas give \(\Omega_{M,d}(\sqrt N)\) choices of s even in the prescribed residue class, so every move can avoid all other skeleton sites, previous interiors, terminals and a sufficiently small square-root-size deleted set. This realizes a simple neutral path between any two core sites of the same class mod 2M, preserving both marks, with bounded length. Reverse moves have the same ordinary contribution and zero signed contribution.

## Lift a feasible word with both marks

For a bounded-length link of parity κ, ordinary c and alternating z, the only word-level conditions are \(c_r\equiv z_r\bmod2\) and \(\sum z_r\equiv\kappa\bmod d\). In fact solve \(P_r+Q_r=c_r,\ P_r-Q_r=z_r\bmod d\) for the positive and negative occurrence counts: divisibility by 2 gives a solution mod d. Choose nonnegative representatives and append a multiple of d to one count to make \(\sum(P_r-Q_r)=\kappa\) exactly. Alternating the lists gives a bounded word with the desired pair of marks. Its endpoint class is forced by the square-reflection congruence \(\sum r^2z_r\). Use the fresh-vertex word lifting from the signed simple linkage, and the new *jointly neutral* height correction at the end. Outside endpoints first enter the core by a fresh genuine edge, subtracting its known marks by the concatenation law; this preserves the compatibility conditions. This realizes each feasible bounded link after small square-root exclusions.

## Exact length by a zero-class trunk

For each i choose two unused ports \(u_i,v_i\) in the scaled copy \(M^2[1,\lfloor N/M^2\rfloor]\). Choose an even-length marked suffix from \(v_i\) to \(y_i\) with alternating vector \(z_s=-y_i(e_1-e_0)\bmod d\), and ordinary vector \(c_s=z_s\bmod d\). These satisfy both word conditions and the endpoint congruence. Prescribe an even-length prefix from \(x_i\) to \(u_i\) with alternating vector
\[
 z_p=z-\kappa e_0-(-1)^\kappa z_s .
\]
Its sum is zero and its weighted sum is \(x_i\bmod2M\), as required. Prescribe its ordinary counts for r≠0 as \(c_{p,r}=c_r-c_{s,r}\), and freely set \(c_{p,0}=z_{p,0}\). The componentwise parity conditions hold because signs agree mod 2 and \(c\equiv z\bmod2\). Build all prefix and suffix links disjointly, reserving the other ports, using the bounded-link result above.

Fill each trunk with exact length \(\ell_i\) minus the two partial lengths, using the [exact-length theorem](slack_seminar_square_sum_exact_lengths_full_budget_20261209.md) inside the scaled copy. Its budget holds with a sufficiently small \(c_{M,d}\), and a sufficiently large \(L_{M,d}\) leaves the required lower bound on each residual length. The trunk's parity is κ since both outer links are even. Every trunk edge is class 0, so its alternating vector is \(\kappa e_0\), and the full alternating vector is \(z_p+\kappa e_0+(-1)^\kappa z_s=z\). Ordinary nonzero counts were already correct; the exact length forces the ordinary zero count via the histogram sum. No labels or vertices are changed after the two readings have been glued.

## What the earlier absorber bank contributes

The [older square-sum absorber tree](chanpak_graceful_ternary_20261115/SQUARE_TREE.md#-from-the-berggren-shell-to-a-fixed-aperture) likewise separates a short genuine square-sum path from an exact change of frame. Its shell (a^2+b^2=c^2+1) changes the parent sum by a fixed multiplier and preserves a branch address. Here the operation is instead additive in physical height and neutral in *two* residue ledgers. These are complementary mechanisms: the absorber tree preserves an address, while the present packet proves which coordinates can be independently prescribed. Neither result alone transfers this freedom to prescribed tournament Hamilton-path counts.

## Finer read: separate odd- and even-position histograms

The same neutral construction proves the finer [odd/even-position readout](https://app.slack.com/archives/C0CR5PHT4LR/p1796859613063519) without refining any root lift modulo \(2M^2\). Each four-step packet contributes \(e_r+e_{r+h}\) to *each* parity-position histogram, not 2 in each. So take q=d packets per macro displacement instead of d/2. The same bounded splitting and detour rule applies, and now the replacement is neutral modulo d separately in both counts.

Write \(P_r,N_r\) for those separate counts. For a bounded path of parity κ, it is enough that \(\sum(P_r-N_r)\equiv\kappa\bmod d\) and the signed weighted endpoint invariant holds. To lift the word, take nonnegative integer representatives for each list and add a multiple of d to one coordinate to make the difference of totals exactly κ. The previous fresh-edge lift and the d-fold neutral correction then work without alteration, including the endpoint-core adjustments.

For exact length \(\ell\), require \(\sum P_r=\lceil\ell/2\rceil\), \(\sum N_r=\lfloor\ell/2\rfloor\) modulo d, together with the signed weighted endpoint condition from \(P-N\). Choose the even suffix with \(P_s=-y(e_1-e_0), N_s=0\) modulo d; both totals are zero. Before choosing the even prefix, subtract from the desired pair of vectors the reference trunk contribution \((\lceil\ell/2\rceil e_0,\lfloor\ell/2\rfloor e_0)\) and the suffix pair, swapping the latter's two coordinates if \(\ell\) is odd. The remaining prefix counts both have total zero modulo d, and their signed weighted sum is the correct prefix value. Thus both outer connectors have lengths divisible by \(2d\), so the actual shorter trunk has exactly the same parity-count vector modulo d as the reference trunk. This proves the stronger joint theorem using the original modulus \(2M\) throughout the lifting step.
