# A nested Lucas time pair has an exact split, not a half-charge

The [two-block Lucas XOR certificate](https://github.com/eliottcassidy2000/math/blob/c5fec7e7a2d1b5223a3973a9f9449b8fe2f4eb20) correctly counts each pulse in two of three readings when both time-block presence patterns are possible. The absolute cone length supplies a further bit: in one half of its length phases the two high block labels are nested submasks. Then a later-only pulse is impossible, and the two relevant reads price **disjoint** families rather than an overlapping pair. This improves the bound on those lengths without looking at any additional primes.

## Phase-sensitive inequality and its higher-dimensional version

Use \(P,M\) dyadic, allowed right deletions \(r<P\), \(n=PQ+s\) and the same retained low addresses \(x=(s-y)\bmod P\) as in the two-block proof. In sheared rows \(w\), the high argument is \(Q-w-1\). The first aligned complete \(M\)-block starts at
\[
 w_0=Q\bmod M,\qquad Q-w_0-1=M h+(M-1),\quad h=\lfloor Q/M\rfloor-1.
\]
The next complete block has high label \(h-1\). Within each block the lowest \(\log_2 M\) bits run through their full reversed range. Its Pascal inversion groups each pulse into one coefficient slot with the **same low gate** in both blocks. The remaining upper mask tests the block label. When \(h\) is odd, \(h-1\) is its low-bit deletion, a submask of \(h\). Thus a pulse present in the later block is present in the earlier one with the same gate in both. The only nonzero presence patterns are \((1,0)\) and \((1,1)\). For observed slot words \(v_0,v_1\), these types are read separately by
\[
           v_0+v_1,\quad v_1.
\]
Consequently the exact price in the relaxed two-type dictionary is \(\ell_D(v_0+v_1)+\ell_D(v_1)\), where \(\ell_D\) is the minimum XOR number of gates. For actual routes this gives a lower bound, and either norm can be capped if one only certifies costs through a small depth. Crucially this separation holds for \( \lfloor n/(PM)\rfloor\) **even**. If that quotient is odd, \(h,h-1\) are incomparable and one must not use the same sum; the earlier three-reading bound remains valid.

More generally take a group of \(2^j\) full blocks whose high labels exhaust an aligned \(j\)-cube (all higher bits fixed). A pulse has a fixed high subset mask on this cube. Binary Pascal inversion across the blocks separates these masks exactly: each pulse pays in one of the \(2^j\) coefficient reads. Thus the sum of the low-word costs, after the block inversion as well as the within-block inversion, is a valid lower bound. It is exact in the relaxed independent-gate family for that aligned group, but no claim is made that its solutions assemble into a legal backward route. The two-block formula is the first nontrivial case, and it uses the already-read first two blocks on the indicated length phases.

## Exact finite prime replay, without additional labels

Keep \(P=64,r=31\) and the same 30 low-phase sample as in the [earlier replay](https://github.com/eliottcassidy2000/math/blob/5ccd9a1d4b64968528bc9dcc3aa5bd24206570c7/research/gilbreath_two_block_lucas_xor_toll_replay_20261214.mjs). Use its capped norm: zero, one gate, two gates, or at least three. The one- and two-gate sets have 828 and 258,298 members including zero. Sweep every \(0\le s<P\) and \(0\le w<M\). At each slot put \(a=\mathrm{out}[0][j]\), \(b=\mathrm{out}[1][j]\); replace the three-reading price by \(\mathrm{cost}(b)+\mathrm{cost}(a\mathbin{\mathrm{xor}}b)\) and minimize the total. This replay retains the physical borrow corrections and the same phase order in the two reads.

| \(M\) | Prime labels read | Minimum aligned score | Minimizing \((s,w)\) | Forced odd tolls on the length phase |
|---:|---:|---:|:---:|---:|
| 256 | 49,216 | 1,533 | (2,79) | 1,501 |
| 512 | 98,368 | 3,068 | (21,254) | 3,036 |

As before the pulse budget is \(H+r+1\); the pending prefix is valid when \(n\ge P(3M+1)+r\). At \(M=512\), this is \(n\ge98,399\); on the additional phase \(\lfloor n/32768\rfloor\) even, the route pays at least 3,036 odd siblings instead of the unconditional 2,523. If a first even orange arrival has last black depth at most \(31\), this requires a prime gap of at least **6,076** in the newest-32 source band. This is a phase-conditional improvement of a fixed-band certificate, not an asymptotic exclusion or a growing last-black bound.

Archive routes: [the nine-fourths quartic mesh](../05-knowledge/results/rh_quartic_mesh_nine_fourths_parity_20261208.md) uses asymmetric sampling rather than charging both perspectives equally; [the Pisano quaternion clocks](../05-knowledge/results/pisano_quaternion_three_geometries_20261202/README.md) retain the clock phase along a transport; [the dyadic half-trace envelope](../05-knowledge/results/half_trace_moore_full_dyadic_envelopes_20261209/README.md) separates an ordinary projection from its marked complementary read. Here the exact subset order decides when the complementary read counts disjoint pulses.
