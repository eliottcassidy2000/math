# Ternary erasure on strong tournament grafts with up to nineteen clocks

**Proved using the certified clock banks.** A fixed literal strong S225 graft family can reach every simultaneous prescribed output at its 17 clocks, with a unit at 3, by one target-dependent shortcut Collatz word. The [two fixed seeds](chan_pak_fixed_two_seed_nineteen_clocks_20261210.md) extend exactly the same claim to 19 clocks. The word can be chosen with exactly \(r\) odd steps when the target modulo \(3^r\) is a unit, and length at most
\[
                 \left\lfloor\frac{13(r-1)+81}{6}\right\rfloor+2 .
\]
For this chosen word, the entire ternary cylinder is **independent of the starting count modulo \(3^r\)**. Neither the modulus of the graft-depth progression nor the least-depth bound pays for additional powers of 3. At the other 16 primes the output can be arbitrary, including **even** at 2, although the literal starting count is odd. The same argument applies to the separate [two-seed 14-clock bank](https://app.slack.com/archives/C0CR5PHT4LR/p1796944503385029) when using its certified clocks. This is finite residue control, not bounded integer height or coverage by an infinite itinerary.

## 1. The affine carry uses the clocks unevenly

For the unit target \(y_3\bmod3^r\), use the [local ternary controller](collatz_ternary_lookahead_potential_20261210.md) to strip \(r-1\) digits, then reach the remaining mod-3 unit from 0 in one or two steps. The resulting word \(w\) starts odd and has exactly \(r\) odd symbols. Its affine map is
\[
                 F_w(x)=\frac{3^r x+c_w}{2^H}.
\]
In particular \(F_w(x)\equiv y_3\bmod3^r\) for **every** \(x\) as a formal affine map, not just for a chosen valuation. The dyadic sidecar is what makes the formal map physical.

Indeed \(w\) has one dyadic start residue \(a\bmod2^H\), with \(a\) odd, and for any integer \(t\),
\[
                 F_w(a+2^H t)=F_w(a)+3^r t.
\]
To reach any \(y_2\bmod2^{e_2}\), choose \(t\bmod2^{e_2}\) by inverting \(3^r\). This is a single odd start residue modulo \(2^{H+e_2}\). For each odd \(p\ne3\), inverting the affine map gives the start residue \(3^{-r}(2^H y_p-c_w)\bmod p^{e_p}\).

Apply [the one-seed 17-clock certificate](chan_pak_graft_norm_clock_zero_shadow_20261210/README.md) to those start residues, taking any built-in base class at 3 rather than requesting higher ternary precision. The chosen graft-depth progression produces real positive Hamilton counts with the valid parity word and all prescribed outputs. The alternative fixed-menu certificates work identically, choosing one seed for the whole combined input, not a different seed for different clocks. In particular the nineteen-clock lift keeps the same fixed overlap at 2 and computes deeper dyadic digits in the selected seed, exactly what the parity-word cylinder requires.

The lifting proofs for the banks give a conservative common progression modulus dividing
\[
 P_0\,2^{H+e_2}\prod_{\substack{p\in {\cal B}\\p\ne2,3}}p^{e_p},
\]
where \(P_0\) is a fixed common multiple of the base periods of that bank. Any requisite burn-in at 2 is \(O(H+e_2+1)\), from the contracting component divisible by 2; the other lifting constraints have no growing burn-in. Thus the first witness afforded by this progression has depth at most the displayed modulus plus \(O(H+e_2+1)\). This is a worst-case progression bound, not the [first-arrival law](slack_seminar_chan_pak_graft_first_arrival_law_20261210.md) or its [two-seed extension](hardy_graft_two_seed_first_arrival_20261210.md); in particular the bound can still be exponential in ternary **digits** and the associated Hamilton count exponential in depth. If exact initial \(v_3(x)=r\) is independently desired then it costs a 3-adic start cylinder, but it is not needed for output control.

## 2. An odd prefix can spend away zero-only clock holes

Suppose a further bank is proved to cover arbitrary required **unit** start residues at \(m\) additional odd primes, in conjunction with the earlier constraints, but some zero-start phases are missing. Let the multiplicative order of \(2/3\) exceed \(m\) at each additional prime. Allow a prefix of \(k\) consecutive odd steps before \(w\), where \(0\le k\le m\) is chosen once for all primes.

If \(a_p\) is the formally required start residue before the unprefixed word, then the required residue before the new prefix is
\[
                        (2/3)^k(a_p+1)-1 .
\]
For each of the \(m\) primes, either \(a_p+1=0\) modulo \(p\) and no \(k\) gives zero, or at most one \(k\in[0,m]\) is forbidden by the order assumption. One \(k\) therefore avoids all zero holes. The ternary erasure is unaffected by prepending anything; the new word still starts odd and the dyadic prescription is computed for the whole word. Every required lift at the added prime is a unit. This removes a zero-only obstruction at cost at most \(m\) extra steps, **conditional on the joint unit-only bank**.

For example \(\operatorname{ord}_{383}(2/3)=191\) and \(\operatorname{ord}_{479}(2/3)=239\), so this prefix mechanism could lift a two-prime unit-only extension of the bank to full post-Collatz outputs at both. The [known norm shadows](chan_pak_graft_norm_clock_zero_shadow_20261210/README.md#the-quadratic-subfield-norm-obstruction) explain why one might target that weaker unit-only property first; the cited local stripe repairs do not by themselves establish it. This is a separate knob from adding a transitive sink: the latter changes the physical trace multiplier; this one leaves the graft unchanged and moves the demanded residue inside the affine readout.

## 3. Source precision is the operative distinction

The period bound does not depend on which 3-adic lift the bank happens to supply above its fixed base level. By contrast, with a fixed short-order H29 menu the required honest dyadic cylinder cannot be freely selected, and the [exponential literal readout obstruction](shared_root_radix_lattice_20261210.md#4-a-collatz-loss-that-modular-controllers-cannot-pay-for-this-grammar) applies. The target module gained here is programmable erasure of a ternary input, not an economical exact integer constructor.

## 4. Literal Collatz readout cannot erase the ordinary height barrier

After up to \(H\) honest shortcut steps every positive integer is at least its start divided by \(2^H\), since even the odd step never decreases by a larger factor. Thus outputs at most \(X\) must come from starting counts at most \(2^HX\). Each distinct starting count supplies at most \(H+1\) outputs, regardless of the number of affine words on paper.

For either fixed nineteen-clock menu, the dominant-root growth quoted in its proof gives \(O(\log X+H)\) starting counts in this range. Hence the number of distinct outputs below \(X\) is
\[
                         O((H+1)(\log X+H)).
\]
Even permitting the full variable suffix and depth, the [two-knob growth census](slack_seminar_chan_pak_sink_family_height_census_20261210.md) gives only \(O((H+1)(\log X+H)^2)\) actual outputs. In particular any scheme covering a positive fraction of \([1,X]\) from these two grammars requires respectively \(H\gg X^{1/2}\) or \(H\gg X^{1/3}\), for all sufficiently large \(X\) on which that fraction is covered. The exponents are necessary, not claimed sharp. So selecting a linear-length word in the number of residue digits changes what the finite clock reads, without overcoming the ordinary size obstruction.

The same counting inequality is independent of the CRT proof: a grammar with \(O((\log X)^d)\) seed counts below \(X\) can deliver only \(O((H+1)(\log X+H)^d)\) through depth \(H\). For the [four-dimensional equal-scalar suffix grammar](slack_seminar_chan_pak_equal_scalar_suffix_height_census_20261210.md), this is the distinct necessary horizon \(\gg X^{1/5}\) at positive output density. It does not apply to the [interleaved suffix word grammar](hardy_interleaved_suffix_exponential_count_family_20261210.md), which has genuinely polynomial rather than polylogarithmic seed counts, or to freely composing unrelated tournament families. Likewise, the [raw 3-by-7 obstruction](cauchy_chan_pak_3_7_hole_two_suffix_repair_20261210.md) is a constraint on simultaneous *starting* residues; it cannot on its own obstruct a post-readout construction which uses a joint dyadic/septimal bank and erases the ternary start.
