# Independent Smith phases in one field, with exact faulty-read budgets

The [two-boundary construction](https://github.com/eliottcassidy2000/math/blob/32cf584fad351748d3ffc45c929f4e1cee7a8225/research/marked-smith-clock-full-spectrum-phase-selector-two-boundaries.md) isolates one inverse phase pair. All its phase switches can coexist **independently in one marked number field**. This yields an exact observer separation, not merely a succession of separate indistinguishable pairs.

Fix L≥3 and n=floor(L/2). At each pair ±i, 1≤i≤n, prescribe a first different moment m_i≥2 (even at the midpoint). There are 2^n distinct integral orders with the same primitive integral element in a single degree L·Σ_i 2^(m_i−1) field. They agree at other places, and every full local Smith read at an exponent with phase ±i sees precisely one bit i. Phase zero sees none. A valid read can be made at any positive exponent of the chosen phase. With all m_i=2, total degree is 2Ln.

For this family an observer allowed e arbitrary lies and s reported erasures among the power reads needs exactly
```
nonadaptive: n(2e+s+1),
adaptive:    n(e+1)+e+s.
```
These are worst-case query counts for recovering the entire Smith clock **within the displayed family**, when repeated powers of a phase are permitted. Questions are single powers, not arbitrary polynomial probes or simultaneous linear combinations of several phases.

## Put the witnesses in one field

For each i take the positive and negative multisets of cyclic monomial orders from its boundary stencil. Both occupy 2^(m_i−1) copies of the same split Q_p-algebra at a prime p≡1 mod L. Use the same mean exponent B large enough for all stencils. Define a local order by choosing either side at each i and taking their direct product. At phase ±i all other blocks have identical multisets regardless of their individual choices. Adding their common multiset cannot erase the nonzero signed difference from block i. Thus each switch is observable independently and the 2^n orders are distinct.

The [same-field gluing](https://github.com/eliottcassidy2000/math/blob/3226b6021d3d8eb244f71edba23e268e759b1741/research/marked-smith-clock-arbitrary-order-single-number-field.md#descent-to-one-number-field-with-a-primitive-mark) works simultaneously for this finite family: separate all local coordinates using shifts of sufficiently high p-adic valuation; choose the CRT when all shifts divided by the old marks lie in 1+p times every candidate order; then approximate the split characteristic polynomial by one global Eisenstein polynomial. The new primitive mark differs by a unit in every candidate completion, preserving all powers. Impose these completions at p and the common maximal order away from p. This construction uses the same rational mark for every choice.

## Read budgets

For a fixed bank, changing only bit i changes exactly the slots assigned to its phase. If their number is at most 2e+s, erase at most s and split the remaining disagreements into e lies on each side. Thus every phase needs 2e+s+1 slots, which also suffices by majority.

Adaptively process each bit until e+1 matching copies of one of its two valid spectra have been seen; only the true spectrum can occur that often if it is wrong, so this identifies each bit. The transcript has n(e+1) successful matching reads, at most e other non-erased answers and at most s erasures. Distinct exponents in the same phase can be normalized by subtracting their known common baseline.

For the lower bound, spend s erasures first, then give a consistent clean value for each bit until the last bit is about to receive its (e+1)-st nonerased answer. Every bit must reach that count on a clean transcript, since flipping one with at most e clean answers could otherwise explain all of them as lies. Just before this final bit crosses the threshold, the other bits already have e+1 clean answers and it has e. Return the opposite value on its next e reads. Both choices for that bit then remain feasible, each treating e of its answers as lies. Probes at other phases cannot distinguish the two, so one more read of this phase is necessary. Counting those disjoint reads and the s erasures proves n(e+1)+e+s, even with an arbitrary adaptive phase order.

For instance L=10, e=s=1 requires 20 fixed power reads but only 12 adaptive ones on the same 32 marked orders. This is an explicit finite fault model built from actual integral orders, not a statement about which probes the released Lean quotient exposes.
