# Two typed local tests: Satake positivity and quantified separators

December 12, 2026. Two finite structural tests for the new research lanes. Neither proves its motivating conjecture. The first is an exact unramified certification criterion; the second is a compositional information bound in an unconstrained finite table model.

## Generalized Ramanujan: an exact finite-place observer

The full question concerns a unitary-central-character cuspidal representation of GL_n over a number field at **all** places. For this test take an unramified finite place, with unitary normalizations, and Satake multiset α. Unitarity makes α invariant under z↦1/conj(z), including multiplicities. Tempered at this place means every |α_i|=1. Positive moments s_k=Σ α_i^k follow from the characteristic polynomial by Newton identities; negative moments are conjugates.

Let β_i be the d distinct parameters, m_i their multiplicities, V the n×d matrix V_ji=β_i^j for 0≤j<n, D=diag(m_i), and P the permutation of reciprocal-conjugate pairs. The Hermitian Toeplitz matrix T_jk=s_(j−k) factors as VDPV*. Indeed conjugation at the paired root gives β_i^(−k). The first d Vandermonde rows have full column rank. Thus the nonzero inertia of T is that of DP. Each unit-circle fixed parameter contributes one positive eigenvalue; each off-circle pair contributes one positive and **one negative** eigenvalue. Therefore T is positive semidefinite exactly if the local representation is tempered. This is an exact algebraic observer; rounding needs a separation margin.

The test using raw consecutive moments needs size n uniformly. For n≥2, begin with a double root 1 and n−2 distinct unit-circle roots away from 1. The size-(n−1) compression at that point is positive definite by the Vandermonde argument, and remains positive definite after the pair at 1 is changed to e^ε,e^(−ε) for sufficiently small nonzero real ε. Unitarity symmetry and product modulus remain, but the multiset fails temperedness. This is an abstract multiset, not a cuspidal counterexample. Also, it does not give a lower bound on the number of independent Hecke coefficients: given the determinant e_n, the identity e_(n−k)=e_n conj(e_k) reconstructs the other half from the first floor(n/2) elementary coefficients.

**Method to borrow, not a resolution.** [Blomer–Brumley](https://annals.math.princeton.edu/wp-content/uploads/annals-v174-n1-p18-p.pdf) extract a large local symmetric-square coefficient and combine twist averages, functional equations and Kloosterman estimates to control its size; the conclusion bounds non-tempered exponents rather than forcing zero in general. [Allen et al.](https://www.cambridge.org/core/journals/forum-of-mathematics-pi/article/ramanujan-and-satotate-conjectures-for-bianchi-modular-forms/0A073881B84E8654DB6D11D064B78A4B), Lemma 6.1.3, use arbitrarily high potentially automorphic symmetric powers in their setting: a deviation is multiplied by the power while the local automorphic exponent bound remains bounded. With compatible lifts at the place for unbounded powers this forces unit modulus; those lifts are precisely the hard global input, not supplied by the Toeplitz test. [Lafforgue's theorem VI.10](https://www.laurentlafforgue.org/math/fulltext.pdf) is a function-field result; its shtuka method is a source of constructions, not a solution over number fields. Treat archimedean and ramified places separately from the matrix test.

## Boolean PH: a separator is sometimes a family, not a mask

Let a finite shared separator U have q=2^s possible assignments, with one s-bit label per assignment. Two pieces have finite nonempty private domains and local relations R(x,z), S(y,z). The exact terminal question is

    ∀x ∀y ∃z∈U [R(x,z) ∧ S(y,z)].

Each piece is a family F of allowed masks A_x={z:R(x,z)}. Replace F by its inclusion-minimal antichain. Context composition is pairwise intersection followed by minimization, a well-defined associative operation with unit {U}. To see necessity, use contexts that have a single allowed mask B: the composed condition fails iff some A∈F lies in U\B. Those answers determine the whole upward closure and precisely the minimal antichain. Every nonempty antichain is realizable by a finite table. If D(q) is the number of antichains of 2^U, excluding the empty family gives exactly D(q)−1 observational states and hence ceil(log₂(D(q)−1)) bits in an optimal fixed-length summary. In particular arbitrary subfamilies of the middle layer, adjoining the mask U to keep the private table nonempty, already give at least binom(q,floor(q/2)) bits for q≥1. The standard Dedekind asymptotic is in [Kleitman](https://doi.org/10.1090/S0002-9939-1969-0241334-6).

The same lower bound holds to a constant factor for a bounded-error public-coin summary. Treat membership in the middle-layer subfamily as independent uniform bits indexed by its masks C. A context with the single mask U\C reads the membership bit at C. If each bit is recovered with error ≤ε<1/2, then conditional entropy of each bit given the message and public coins is at most h₂(ε). By subadditivity, a length-b summary must have b≥(1−h₂(ε))·binom(q,floor(q/2)). This random-access argument applies to context-independent summaries, not policies that inspect both complete pieces.

Moving the shared choice to the front gives ∃z∀x∀y. Then the exact summary is **one** q-bit intersection mask; singleton contexts distinguish every such mask. Proper coordinate projections do not repair this loss: even and odd parity masks agree on every proper face but have empty intersection with each other. A small repetition witness is the predicate x≠z: t copies can collectively eliminate all options iff t≥q. This exponentially long repetition uses a small local formula, not an efficient way to encode exponentially many independent private inputs in a short Boolean instance.

An opposite tractable control is a terminal system of affine equations over F₂: every quantifier prefix remains decidable by successive projections for ∃ and intersections of the two affine slices for ∀. Gaussian elimination maintains the affine description. For ∀x∃z Az=Bx+c, the condition is im(B)+span(c)⊆im(A). Linear or Smith-style gluing alone therefore does not make a lower bound for general quantified Boolean circuits.

**Method to borrow, not a resolution.** [Håstad, Rossman, Servedio and Tan](https://arxiv.org/abs/1504.03398) simplify competing bounded-depth circuits by random projections while preserving an alternating Sipser target and prove noncollapse relative to a random oracle. This is not unrelativized noncollapse. With a PSPACE-complete oracle, every fixed level is contained in PSPACE by a space-bounded simulation and already P with that oracle is PSPACE. Thus a proof that works unchanged for arbitrary common oracles cannot separate the levels. [QBF treewidth bounds](https://arxiv.org/abs/1910.01047) are an appropriate comparison for separator size; the exact table bound above is not a succinct-circuit lower bound. [The cited arithmetic hierarchy release](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/379.md) is about arithmetic circuits over fields, not Boolean PH.

## Replay for the quantified separator

```js
const pop=x=>{let z=0;for(;x;x&=x-1)z++;return z;};
function min(F){F=[...new Set(F)];return F.filter(a=>!F.some(b=>a!==b&&(a&b)===b)).sort((a,b)=>a-b);}
for(const q of [1,2,4]){
 const N=1<<q,U=N-1;const G=new Map();
 for(let f=1;f<1<<N;f++){
  const raw=Array.from({length:N},(_,a)=>a).filter(a=>f>>a&1);
  const m=min(raw);G.set(m.join(","),m);
  for(let b=0;b<N;b++)if(raw.every(a=>a&b)!==m.every(a=>a&b))throw Error("observer");
 }
 const signatures=new Set();
 for(const m of G.values())signatures.add(Array.from({length:N},(_,b)=>+m.every(a=>a&b)).join(""));
 if(signatures.size!==G.size)throw Error("minimals distinguish");
 let merges=0;
 for(const a of G.values())for(const b of G.values()){
  const m=min(a.flatMap(x=>b.map(y=>x&y)));
  if(!G.has(m.join(",")))throw Error("not closed");merges++;
 }
 const F=Array.from({length:q},(_,i)=>U^(1<<i));
 let A=[U];
 for(let t=1;t<=q;t++){
  A=min(A.flatMap(a=>F.map(b=>a&b)));
  if((A[0]===0)!==(t===q))throw Error("repetition");
 }
 console.log({q,states:G.size,merges});
}
```
