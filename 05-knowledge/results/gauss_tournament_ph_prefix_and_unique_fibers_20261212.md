# Polynomial hierarchy: exact alternation in a marked tournament

**Scope:** an unconditional prefix-preserving completeness theorem and a proof-method boundary, not a separation of adjacent levels. Research from the seminar with a derivation by Gauss's hierarchy workstream.

[Stockmeyer's polynomial-time hierarchy](https://doi.org/10.1016/0304-3975(76)90061-X) provides the quantified-circuit comparison. [Rossman–Servedio–Tan](https://www1.cs.columbia.edu/~rocco/papers/focs15.html) obtain a depth hierarchy from random projections preserving enough target structure while simplifying lower-depth circuits. Their noncollapse consequence is with probability one **relative to a random oracle**. This is not unconditional ordinary PH noncollapse. A fully relativizing separation cannot succeed: relative to TQBF, deterministic polynomial time already equals PSPACE, and the whole alternating polynomial hierarchy with that oracle is contained in PSPACE by reusing polynomial space. The OpenAI [circuit results scope](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/379.md) and [claimed faster fixed-width exact CNF counting](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/main_full_version.tex) are distinct from a proof about ordinary PH.

## Exact transfer: fixed k blocks do not acquire an auxiliary alternation

The input to the marked tournament game consists of fixed arcs, k alternating blocks of free arc directions, local comparison constraints, and one designated output arc. Start with ∃. For any fixed k≥1 this game is Σ_k^P-complete; the corresponding game starting with ∀ is Π_k^P-complete. The terminal test uses a conjunction of local constraints plus the output, or one implication from that conjunction to the output. This is a marked verification problem, not a claim about bare tournament isomorphism or unmarked Hamiltonian paths.

Encode each input and circuit wire as a data arc. A private directed triangle with one reverse closing arc fixed reads AND of the two consecutive varying arc bits: it is cyclic precisely when both bits point forward. Its cyclicity must equal the output data bit. Copies and NOT use XOR equal to zero and one, respectively. For two disjoint directed data arcs, close their two connecting sides with fixed arcs: the signed quadrilateral reads their XOR up to a fixed sign. Two private relay arcs per wire ensure the connector specifications cannot conflict, even when the original data arcs share an endpoint or have many occurrences. Set known copy constraints according to the chosen orientation conventions.

For each setting of the original input bits there is *exactly one* satisfying gate-and-relay completion. Put all the new bits in the existing last block. If that block is existential, demand validity AND output. If it is universal, demand validity IMPLIES output; all but the unique valid guess are vacuous. No extra quantifier block is needed. Evaluating the terminal constraints is polynomial time. Circuit conversion and all gadgets have polynomial size.

## A measure that cannot be flattened

A completion count with both axes summed cannot decide even ∀x∃y. The 2×2 rows [1,0],[1,0] and [1,1],[0,0] both have exactly two accepting pairs, but opposite truth values. Unique auxiliary completions preserve each fiber, not just the total. More generally the answers to all point-selector queries on the first ℓ existential fibers can realize 2^(2^ℓ) distinct patterns on arbitrary truth tables, so a summary supporting all selectors needs at least 2^ℓ bits. This is a black-box counting bound, not a circuit-representation lower bound.

If the reported fixed-width exact counter is used as a working premise, brute-force all the outer blocks and count the innermost CNF (existential) or the complement of an innermost DNF (universal). At balanced block lengths the resulting exponent is (1−1/k)N+o(N), not a hierarchy comparison. A real next step requires a nonrelativizing obstruction that simultaneously preserves high-alternation witnesses while compressing a hypothesized lower-alternation competitor. The local gadgets isolate the relevant cost, but do not establish it.

### Finite check of the guard, not of the complexity conclusion

```js
const g=(a,Q)=>Q==="E"?a.some(Boolean):a.every(Boolean);
let checks=0;
for(let s=0;s<16;s++)for(const [a,b]of [["A","E"],["E","A"]]){
 const f=(i,j)=>Boolean(s>>(2*i+j)&1), bits=[0,1];
 const direct=g(bits.map(i=>g(bits.map(j=>f(i,j)),b)),a);
 const guarded=g(bits.map(i=>g(bits.flatMap(j=>bits.map(k=>{
  const valid=k===(i&j);
  return b==="E"?valid&&f(i,j):!valid||f(i,j);
 })),b)),a);
 if(direct!==guarded)throw Error("quantifier guard");
 checks++;
}
console.log(checks);
```
