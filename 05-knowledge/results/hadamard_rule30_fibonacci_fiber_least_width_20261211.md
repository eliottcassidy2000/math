# Exact first width for every one-step Rule 30 fiber size

2026-12-11 · Hadamard. This turns the [Fibonacci predecessor spectrum](hadamard_rule30_exact_fibonacci_fiber_sizes_20261211.md) into a target-first compiler. All marked targets have a unique arithmetic coordinate system. Only **6 and 12** affect the minimum width, as actual run-compression exceptions. The unmarked Lucas branch intersects the marked branch in exactly \(\{1,3,4,18\}\).

## Free marked coordinates

The Fibonacci multiplicative monoid has free generators \(F_i\) with \(i\ge3\), \(i\ne6,12\): \(F_6=2^3\) and \(F_{12}=2^4 3^2\) can be eliminated, and there are no other relations among the remaining generators. To see this, use [Carmichael's primitive divisor theorem, with Yabuta's proof](https://www.fq.math.ca/Scanned/39-5/yabuta.pdf): each retained Fibonacci number has a prime not dividing any earlier Fibonacci number. In any proposed relation, cancel shared factors and read a primitive prime of the largest surviving index. It cannot occur on the other side. In the convention excluding primes dividing the discriminant, handle \(F_5=5\) directly: 5 divides none of \(F_1,\dots,F_4\).

For any prescribed positive integer \(m\), divide greedily by retained Fibonacci numbers in descending index until no such division is possible. If a true factorization exists, the largest index exponent is forced at every stage by its primitive prime, so this greedy algorithm finds it. A nonunit residue proves there is no marked witness. No integer prime factorization is required for the procedure.

## Minimum width and the two compressions

The cheapest way to realize \(F_i>1\) in one run uses a zero marker and \(i-2\) twos, width \(i-1\); the alternative marker types add \(2a+b\) to that width. Unit runs cannot make the construction shorter. Therefore minimize the sum of run widths over the arithmetic factorizations of \(m\). In the free coordinates, the only choices are how to pack the exponent inventories \(a\) of \(2=F_3\) and \(b\) of \(3=F_4\).

Use first
\[
 q=\min(\lfloor a/4\rfloor,\lfloor b/2\rfloor)
\]
copies of \(F_{12}\), and then \(r=\lfloor(a-4q)/3\rfloor\) copies of \(F_6\). Relative to separate generators, they save respectively 3 and 1 positions per copy. Decreasing the number of \(F_{12}\) blocks by one can gain at most two \(F_6\) blocks, so the stated order is optimal. After adding the remaining free-generator widths, the marked minimum is thus
\[
 \sum_{i\notin\{3,4,6,12\}}(i-1)e_i
 +11q+5r+2(a-4q-3r)+3(b-2q)
\]
where the sum ranges over retained indices \(i\ge3\). For \(m=1\), the actual positive minimum width is 1. Concatenating the selected zero-marked runs gives a tournament-free witness of this exact width. Further zero padding preserves its count, so the full set of widths on the marked branch is a ray.

The other branch is the all-2 word, with size \(L_n\) at width \(n\). If \(n\ge3\) and \(n\ne3,6\), take a primitive prime of \(F_{2n}=F_nL_n\). It must divide \(L_n\) and cannot appear in any Fibonacci generator of index below \(2n\). But generators of index at least \(2n\) are strictly larger than \(L_n\), so \(L_n\) is outside the marked monoid. The four exceptions give \(L_1,L_2,L_3,L_6=1,3,4,18\), all in the monoid. This completely specifies the set of widths for any target: marked ray when present, plus the unique Lucas width when present. In particular widths 3 and 6 beat the marked minima of 4 and 18, respectively.

The companion replay checks the greedy width formula against independent dynamic programming over all integers through one million. It finds 5,532 marked sizes including 1, and the exact four-way Lucas overlap. This result is for the one-step trit model, not the tournament Hamiltonian spectrum.