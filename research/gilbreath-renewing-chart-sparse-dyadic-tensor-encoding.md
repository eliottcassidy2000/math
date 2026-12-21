# Sparse dyadic encoding of the renewing Gilbreath lower chart

The [64K renewing wall certificate](gilbreath-65536-renewing-overlap-zero-raw-anchor-certificate.md) uses the entire situated chart modulo 16. This is a substantive input, not free prime data. The earlier [fixed-lower-chart next-bit law](gilbreath_rule90_high_bit_over_fixed_lower_chart_20261214.md) supplies an exact arithmetic-tensor compression: only named half-modulus gate bits must be transmitted, not all lower residues separately. We compute the budgets at the current certificate sizes and state the exact scope of optimality.

## Encoder/decoder
For target modulus 2^q, supply the q raw low bits of each initial gap. Its parity chart is determined by Pascal XOR. Suppose the full chart modulo H=2^k has already been reconstructed. For each gate with lower child q₀:
* use the two lower parent residues and the canonical compatible orientation to compute the known carry;
* if q₀≠H/2, the next child bit is the XOR of parent high bits and carry; even a different compatible physical orientation has no effect at this precision;
* if q₀=H/2, read a single additional bit specifying whether the physical sign differs from the canonical one (equivalently the corrected child high bit).

The decoder knows every active-gate address from the reconstructed lower chart, so the bit stream needs no extra site identifiers. Process gates in topological order; after one precision step, use its result as the lower chart at the next. This uses the same named sign incidence across every overlapping tile; duplicated collar cells need never be transmitted twice. The formula is exactly that of the earlier Rule90 lift, now used as a complete chart encoder instead of only an apex test.

Conditioned on a supplied lower chart and initial high bits, the marked sign bits at this one precision stage are independent in the formal signed-residue model: arbitrary choices preserve the lower chart, and each bit can be recovered from its own next child value and the two parent high bits. Hence one per marked gate is also necessary for reconstructing the **whole** next chart in that formal model. This does not assert an information-theoretic lower bound for actual consecutive-prime signs, nor a global lower bound when the next chart is not requested and one only wants the wall.

## Exact bit counts on the current finite certificates
Let L=(R+1)N−R(R+1)/2 be the number of chart cells, and c_k the number of non-top gates whose actual value is 2^(k−1) modulo 2^k. The encoded input chart length is Nq+Σ_(k=1..q−1)c_k. Direct counting on the actual prime half-gap triangles gives:

```
N      R   target modulus   c_1       c_2      c_3      explicit bits     encoded bits
8192   64       4           260441         —        —      1060800           276825
16384  64       4           521969         —        —      2125760           554737
65536  94      16          3074678    193447    64840     24885820          3595109
```
For 65,536 inputs this is a factor 6.9221 reduction in raw chart bits. Most of the remaining information is the parity→mod4 lift (3,074,678 marks), while the mod8→mod16 precision costs only 64,840 named gate bits, not 6.2 million new bits. The overlap-renewal certificate and linked prefix wheel are unchanged because the reconstructed situated chart is identical. The global cap and arithmetic wheel are separate inputs.

## Why this is a useful fourth-operation budget
The raw parity axis is a pure binary tensor; the next order is sparse sign correction; the integer magnitude axis is the cap and pair-consistency proof. The marked comparison bits are a joint operation on the same two parent addresses, not arbitrary extra cell data. This provides an exact way to ask which parts of the supplied finite chart are substantive and which are algebraically derived without additional reads.

Further progress requires showing that prime adjacency forces the sign corrections or controlling only those needed for the wall rather than reconstructing the whole chart. The formal support hierarchy describes a worst-case information requirement, while the actual chart count gives a separate, much sparser high-precision instance. This compression is exact but remains a finite certificate with nontrivial supplied arithmetic information.
