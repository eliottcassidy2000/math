# Internal XOR faults break the six-report Gilbreath device

[Shannon's seven-gate construction](https://github.com/eliottcassidy2000/math/blob/47cd15e3e4f5a8d7115bd9cc2e286451169077e3/research/gilbreath-six-reports-shared-xor-seven-gates-and-depth.md) has the original two independent faults, one raw cell and one physical report. Add one independent XOR gate output flip of unknown location, in the same execution. In the seven-cell, fixed three-bit quotient sector, **no six-report implementation works**, even with arbitrarily many noiseless-design gates, and even if the extra fault can only strike a last report gate. If all report wires have distinct producing gates, the report count is **at least nine and at most ten**. For independent output circuits the exact count is **ten**, attained at depth three. We do not claim optimality of ten when intermediate gates are shared.

## The actual menu induces every nonzero quotient difference

The published code splits the cells into disjoint blocks of sizes 2,2,3; its kernel is the parity-zero subspace. Each single bad cell flips exactly one quotient bit, and any two desired distinct bit flips can be realized by one cell error in each of the competing executions. Since the original bank works, every clean cross-class difference must have quotient 111 (any other quotient difference could be made zero by at most two raw flips). Given any one cross-class pair, allowing those raw flips gives **every** nonzero quotient difference. So in this quotient-preserving architecture one must separate all eight quotient words against the internal/report noise pattern set, not just a selected pair. This is not a statement about arbitrary encoders with a different kernel or additional physical cells.

## Six reports cannot absorb even one final-gate fault

The seven length-six report lists are punctured simplex codes. In any of them, every nonzero six-bit vector h lies within distance two of a **nonzero** codeword. This is an exact seven-by-sixty-three check (replay below). A last output-producing gate has a nonzero error effect h (indeed a unit error if no other report reads it). One world may have no gate error and the other a fault at that gate; between the two worlds there can be two independent report flips. The covering property supplies a genuine nonzero quotient difference whose report word is that close to h. Those two competing executions can then agree. No change of sharing can remove this ambiguity.

## A lower bound that sees the circuit, and the disjoint-output optimum

When the r reports have distinct producing gates, order them topologically. The fault at report-producing gate i causes h_i with a 1 in position i and zeros before i. Ignore all other possible internal gate errors; each allowed one-world error set E still contains every h_i and every h_i+e_j for j>i, plus zero. For fixed i these r−i+1 entries are distinct, and the least nonzero position separates different i. Thus |E|≥1+r(r+1)/2. The eight quotient-word translates of E must be disjoint in F₂^r. This excludes r≤8: the quotient needs r≥3, and already at r=8 the requirement is 296>256 (the same inequality holds below it). Counting physical reports driven by one common gate requires a separate argument; this bound assumes distinct producers.

For independent output circuits each gate fault toggles a single report, so the added faults form the full radius-two ball (apply the internal fault at the report producer, and the independent report noise anywhere). A binary linear [r,3] code must have minimum distance at least five. The sum of its seven nonzero word weights is at most 4r because each nonzero coordinate functional is balanced. If r=9 and all seven weights are ≥5, they must all be 5 or one is 6 and six are 5. The parity functional on the linear code is either zero everywhere or odd on exactly four words; neither pattern is possible. The same weight sum excludes r≤8. With r=10, take all seven simplex reports plus a second copy of each of three independent basis reports, each computed on its own gates. Every nonzero word has simplex weight four and at least one extra one, giving distance at least five. Independent balanced XOR trees give depth three and 25 gates: the seven rows have total incidence 28, and the three added basis rows have incidences 2+2+3.

The disjoint decomposition used by Shannon plays the same role as the [rooted tournament XOR observer](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb): keep the intermediate location of a fault rather than adding independent bits after the fact. The [Golay overlap bank](https://github.com/eliottcassidy2000/math/blob/aff5aa9b244f40c7801589e3603ec1895d9a6ff3/research/rule90-golay-overlap-parity-sharp-fixed-adaptive-phase-banks.md) shows why a compound footprint may differ from one physical error; the [Paley winding bank](https://github.com/eliottcassidy2000/math/blob/e0705d8b6ee8c034606aa6cffe588f5f9c103ed1/research/paley-seven-sparse-physical-edge-sharp-period-noise-banks.md) similarly distinguishes deleted reports from errors. This pertains to the fixed finite Gilbreath observer, not actual primes.

```js
const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
for(let omit=1;omit<=7;omit++){
 const rows=Array.from({length:7},(_,i)=>i+1).filter(i=>i!==omit);
 const C=Array.from({length:7},(_,i)=>rows.reduce((w,f,j)=>w|((pc(f&(i+1))&1)<<j),0));
 for(let h=1;h<64;h++)if(C.every(c=>pc(c^h)>2))throw Error([omit,h]);
}
```
