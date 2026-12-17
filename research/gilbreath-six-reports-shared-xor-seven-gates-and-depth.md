# Shared XORs cut the six-report Gilbreath encoder to seven gates

The [42 wirings](https://github.com/eliottcassidy2000/math/blob/c2f8e56ef970b443aa61ba251b1466051307c56e/research/gilbreath-six-report-optimal-wiring-exact-fanin-census.md) give a sharp flat wiring count. A circuit may instead compute an intermediate XOR once and reuse it, with free fanout and two-input XOR gates. Under the **same** sensor and report fault model (no additional gate faults), the exact minimum for any valid seven-cell/six-report encoder is **seven gates and depth three simultaneously**. The second result below classifies which of the seven omissions per bank achieve it. Depth counts XOR layers with the sensor bits available at depth zero.

## Why the seven functionals are disjoint block sums

For the first three banks in the source table the three basis masks are 36,65,26; for the next three they are 20,33,74. In either case their supports partition the seven cells into two pairs A,B and a triple C. The seven functionals are the nonempty sums of those three block parities. The published device omits exactly A+B+C. All six report masks are distinct and none is a raw cell, so every output requires its own producing gate.

With no extra gate, consider the first output containing C. Every earlier output contains no C bits, and each raw input has at most one C bit. XORing two such operands cannot create all three C bits. Hence six gates are impossible. With one extra gate, the same first-C argument shows the extra wire must be a sum of exactly two raw C inputs, and the first C-bearing output must be C itself: no operand has the third C bit together with any other block. Therefore C cannot be omitted. Similarly neither A nor B can be omitted: before any output uses that block, only its individual raw bits carry it and the extra wire is already committed to C. The first carrying output can only be that block alone.

If all three basis outputs are retained, seven gates suffice: compute A and B in one gate each, C in two gates, then the three retained composite outputs in three more. For an omitted A, B, or C, eight gates suffice and seven are impossible. Compute the missing parity internally and then compute the four retained composites, giving depth three (use A+B before A+B+C).

## Depth decides one otherwise tied seven-gate encoder

If the omitted composite is A+C, B+C, or A+B+C, the construction uses depth three. If the omission is A+B, seven gates still suffice but require depth four: in a seven-gate circuit the additional wire is necessarily inside C. The output A+B+C can only be formed from two output block sums (a raw input or partial C wire cannot complete all three blocks in the final gate). Its available decompositions are A+(B+C) and B+(A+C), each with a depth-three child. Using one extra internal gate for A+B gives depth three at eight gates.

Thus per sensor bank there are three cost-(7,3) omissions; one cost-(7,4) omission, which can alternatively use (8,3); and three that require (8,3). Across all six banks **18** report designs attain the jointly optimal (7,3). The unique flat incidence-minimizer is one of those three on each bank, but it is not unique under shared-gate cost. Depth two is impossible for every omission: at least one retained output has five or seven inputs, while a two-layer binary XOR depends on at most four.

An explicit seven-gate circuit for masks 26,36,62,65,91,101 uses input unit masks 1,2,4,8,16,32,64:
    10=2 xor 8; 36=4 xor 32; 65=1 xor 64;
    26=10 xor 16; 101=36 xor 65;
    62=26 xor 36; 91=26 xor 65.
All computing and fanout are before the independent report error. The encoder is unchanged as a linear map.

Three archive transfers explain the steps: [Lucas input support](https://github.com/eliottcassidy2000/math/blob/cbb51e9e815d6635bcf4713171753caaec0b5353/04-computation/amm12592_binary_clock_parity_thm2976.py) motivates keeping the first occurrence of an input block; the [Golay overlap bank](https://github.com/eliottcassidy2000/math/blob/aff5aa9b244f40c7801589e3603ec1895d9a6ff3/research/rule90-golay-overlap-parity-sharp-fixed-adaptive-phase-banks.md) separates physical inputs from logical reports; and the [Paley sparse winding bank](https://github.com/eliottcassidy2000/math/blob/e0705d8b6ee8c034606aa6cffe588f5f9c103ed1/research/paley-seven-sparse-physical-edge-sharp-period-noise-banks.md) supplies the comparison between deleting a coordinate and changing hardware. No assertion is made about adaptive gates, erroneous internal gates, or the Gilbreath conjecture itself.
