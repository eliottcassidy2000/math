# Bare Rule 30: arbitrary affine intercepts must occupy disjoint dyadic phases

2026-12-11 · Shannon. This sharpens [Euclid's fixed-gap obstruction](https://github.com/eliottcassidy2000/math/commit/d69800df2cffff5fdb5118a01d4eb2f0b5588cae) for the one-vertex-per-row tower, and uses [Lagrange's left-rim clock and its verified jump sites](https://github.com/eliottcassidy2000/math/commit/6c475a5220dc5e24bc01cd701322c50633d5858d). It does not claim arbitrary embedding rigidity.

Suppose an induced embedding eventually satisfies \(f(qn+r)=pn+b_r\) for \(0\le r<q\), with \(p>q\ge1\) coprime. Then the \(b_r\) are pairwise distinct **modulo \(2^{v_2(p)}\)**, not just modulo p. In particular \(q\le 2^{v_2(p)}\), with no Beatty or monotonicity hypothesis. Whenever \(p/q<3\), the numerator p is a pure power of two.

## The exact right-clock argument

In the right register \(B_t(i)\), prefix evaluation is a continuous function of \(t\in\mathbb Z_2\). A width prefix has a pure dyadic period because updating each coordinate is XOR with a function of lower coordinates. These nested periods are unbounded: if they were bounded, the whole single seed would return after a fixed positive time, whereas the far occupied address moves right by exactly two per step. Thus different dyadic times give different full tapes: in each finite prefix the orbit phases are distinguished modulo its least period.

For any fixed vertex i, comparing its edge with \(qn+r\) for large n yields
\[
       B_{qn+r-1}(i)=B_{pn+b_r-1}(f(i)).
\]
Both sides are continuous in dyadic n, so this holds for every \(n\in\mathbb Z_2\). If \(b_r\equiv b_s\bmod2^{v_2(p)}\) for \(r\ne s\), choose dyadic n and n' making the target times equal. The source times then differ by the nonzero dyadic integer
\(q(b_r-b_s)/p+s-r\); vanishing would imply \(q\mid s-r\) by coprimality. Equality on every i would contradict injectivity of the full right-clock tape. This proves the separation, using all old-vertex traces rather than just the parity of vertex 1. It also shows what every one of the q affine pieces occupies: a whole target dyadic cylinder modulo \(2^{v_2(p)}\).

Because \(q\le 2^{v_2(p)}\), writing \(p=2^{v_2(p)}h\) gives \(p/q\ge h\), with h odd. If \(p/q<3\), then h=1. For fixed gap \(d=p-q\) each value \(v=v_2(p)\) allows **at most one** numerator:
\[
                       p=2^v\bigl(\lfloor d/2^v\rfloor+1\bigr).
\]
Indeed \(0<p-d\le2^v\); reject the candidate if its odd part is even or coprimality fails.

## At least eight columns between later left-clock doublings

Use [Rowland's left-rim recurrence](https://ericrowland.github.io/papers/Local_nested_structure_in_rule_30.pdf), here in the form \(x_j'=x_{j-2}\oplus(x_{j-1}\lor x_j)\), with zero negative offsets. Work only with eventual phase words. If the prefix first reaches period \(P\) at column s, the lower prefix has period \(P/2\). On that lower cycle the return map of \(x_s\) over \(P/2\) steps must be a flip. A reset at any phase would make that return map constant, so \(x_{s-1}\equiv0\); \(x_s\) is complemented by a half-period move. The next column is eventually 1 (it obeys a Boolean OR with \(x_s\)); \(x_{s+2}\) is a time shift of \(\neg x_s\). If \(P\ge4\), both \(x_s\) and \(x_{s+2}\) therefore have even weight \(P/2\) in a cycle.

If the next doubling is at i, its preceding column \(x_{i-1}\) is zero and \(x_{i-2}\) has odd weight in one P-cycle, since its XOR forcing must flip \(x_i\). The zero column's own equation forces \(x_{i-3}=x_{i-2}\). Thus the next doubling needs an equal pair of odd-weight columns starting at \(j=i-3\). It cannot start at \(j<s\) (lower period), nor at \(s,s+1,s+2\) (even weights). If \(x_j=x_{j+1}=Y\), comparing their equations gives \(x_{j-2}=x_{j-1}\land Y\). At \(j=s+3\) this would force \(x_{s+2}\equiv1\), a contradiction. At \(j=s+4\) it requires \(x_{s+2}\le x_{s+3}\). Two consecutive ones of \(x_{s+2}\) violate this since the first resets \(x_{s+3}\) to zero at the following time. If \(x_{s+2}\) has no consecutive ones, its half-period complement symmetry means it has no consecutive zeros either, so has period at most two, also a contradiction. Hence \(j\ge s+5\) and **\(i-s\ge8\)** for \(P\ge4\).

## Consequences for the gap

For odd \(q>5d\), Euclid's corridor provides a small occupied intercept \(b_r\le d+1\) which compares the alternating source offset 3 with a target offset at most \(2d+3\). If the entire left prefix through that index has period dividing p, the target, sampled by p, is constant and cannot match. In this range the new separation forces p to be a power of two, so this condition is automatic as soon as \(v_2(p)\) is at least the prefix's period exponent.

The verified first period-32 column is 87,867. Spacing at least eight means the first period \(2^{v+1}\) for \(v\ge4\) is no earlier than \(87867+8(v-4)\). Thus for \(q>5d\) and \(v=v_2(p)\ge4\) the schedule is impossible whenever
\[
                          d\le43915+4v .
\]
In particular all \(q>5d\) with \(d\le43931\) are excluded (the tiny \(p<16\) cases use the period-two short prefix directly). For **each fixed gap**, only finitely many slopes remain, and the elementary spacing bound gives \(O(d)\) candidates across both regimes. Within \(q\le5d\), the one-numerator-per-v formula gives just \(O(\log(d+2))\). These are upper bounds on candidates before the remaining arc constraints.

## Finite certificate

For \(d\le511\), all \(q>5d\) are excluded analytically. The remaining 1,317 coprime slopes after dyadic separation and Euclid's odd-numerator exclusion were tested by arc consistency in the integer corridor. A domain emptied on the first pass in every case; 10,929,987 local comparisons deleted 195,274 intercept values. Thus no such schedule exists in this entire gap range. Replacement of the wider-range analytical obstruction by finite enumeration is not claimed.

The replay iterates the exact left recurrence, using the return cycle of the 32,768-bit prefix after time 65,536 (period 16). For each residue r, source offset \(s=-2,\ldots,10\) has source signature sampled at \(qn+r-1\). If \(2r-2-s=qj+t\), candidate intercepts \(v=b_r,w=b_t\) must match that signature at target offset \(2v-2-pj-w\), sampled at \(pn+v-1\). When r and t differ, their candidate intercepts must also differ modulo \(2^{v_2(p)}\). Delete a candidate if the other domain has no supporting candidate and continue. Negative measured offsets are zero. All comparisons are on the exact cyclic phases, not late orbit guesses.
