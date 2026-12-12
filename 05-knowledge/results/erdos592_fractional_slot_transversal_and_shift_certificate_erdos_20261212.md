# Erdős #592: fractional palettes survive ordinal gluing and slotwise erasures

**PROVED:** a sufficient criterion for a full-order independent set, and its finite dual obstruction. **OPEN:** whether the criterion applies to every triangle-free graph on Ω = ω^(ω³). No split or lift of Darby's actual witness is claimed.

The earlier [slot-owner lemma](erdos592_ranked_biclique_owners_and_tensor_slots_erdos_20261212.md) uses a finite coloring and an ultrafilter. Here the first step uses a countably additive randomized palette. Unlike an ordinary finite palette, it can have an unbounded number of deterministic color classes. The arithmetic motivation is the difference between positive coverage and coverage after erasure; the statement uses ordinal order rather than the size of a finite carrier.

## 1. Uniform survival preserves countable ordinal rank

Let X have order type ω^ξ for ξ countable, and let A be a random subset of X with measurable coordinate events. If every point is in A with probability at least ε, then

    P(ot(A) = ω^ξ) ≥ ε.

For ξ=0 this is the one-point assumption. For ξ=η+1, split X into successive intervals of type ω^η. By induction, the event that a given interval retains its full type has probability at least ε. Infinitely many such events occur with probability at least ε: intersect the decreasing tail unions, each of measure at least ε. Those successes recover ω^η·ω. For a limit ξ use successive intervals of types ω^ξ_n with ξ_n strictly increasing cofinally to ξ, and use the same tail unions. These decompositions have the requisite order type, so one can use fixed copies of the constituent intervals. The full-type event is Borel by countable recursion. In detail, for an ordered subset Y of X, the predicates ot(A∩Y)≥β+1 are the union over y∈Y of the event y∈A intersected with ot(A∩(Y∩(-∞,y)))≥β. For a limit use a cofinal sequence. No independence between interval events is needed. A positive but nonuniform marginal alone is insufficient: choose one integer geometrically at random.

## 2. Fractional slot-transversal theorem

Let a countable ordered graph G contain successive disjoint slots S_i, i∈I, with ot(I)=ω^λ and ot(S_i)=ω^δ_i; the slot ranks may vary. Write its edges on the union as H∪R, where R is an undirected error graph, and assume

    ot(N_R(x) ∩ S_i) < ot(S_i)   for every x and i.

Suppose that every finite induced subgraph of H has fractional chromatic number at most one fixed K. Equivalently, for every finite set F and every probability weight w on F, some H-independent subset of F has w-mass at least 1/K. For the equivalence, separate the convex hull of the independent-set incidence vectors from the coordinatewise upper orthant starting at the constant vector 1/K; a separating functional has nonnegative entries and can be normalized to a probability vector. Conversely, averaging any weighted mass with a law on independent sets satisfying the coordinate bounds proves the weighted condition.

There is a single probability law on H-independent subsets of the union with each marginal at least 1/K. To see this, take the finite laws on increasing exhaustions of the countable vertex set, extended by zero outside each exhaustion. Pass to a diagonal subsequence of all cylinder probabilities. Its consistent finite laws give a countably additive law on binary sequences. Every edge is avoided almost surely and there are only countably many edges. Marginal bounds pass to the limit.

By section 1 each slot keeps full type with probability at least 1/K. Apply section 1 again, now to the random subset of the index order I consisting of those full slots. With probability at least 1/K, the good slots themselves have index type ω^λ. Fix one realization on which this holds and H has no edges. Enumerate the good slots in **natural-number enumeration order**, not in their ordinal order. Each time, remove from the next slot the R-neighbors of the finitely many points already selected. A finite union of subsets of order type less than ω^δ_i still has order type less than ω^δ_i (the natural-sum bound for a finite shuffle). Therefore the retained full-type subset of this slot has a point left. Selecting it gives a G-independent transversal; read in ordinal order it has type ω^λ. One can restrict the assumptions to any full-order subfamily of the slots.

**Specialization to Ω.** For each δ<ω³, ω^δ·Ω=Ω, so a uniform layout of Ω slots of type ω^δ exists. The error degree need **not** be small in ambient order: a hub linked to one point in each of Ω many infinite slots has Ω many neighbors in ordinal order. It nevertheless meets the theorem's slotwise erasure condition. Conversely, if G has no independent set of order Ω, then for every full layout, every admissible symmetric erasure R⊂G, every full-order subfamily of slots, and every finite K, the remaining H has a finite weighted certificate: all independent subsets of some finite F have mass **strictly less** than 1/K. This is a stronger diagnostic than finding finite graphs of high ordinary chromatic number.

## 3. A countable overlap dictionary and a sharp control

Give a vertex x two disjoint finite tag sets L(x), U(x). Put an H-edge whenever required only between vertices with an opposite-tag collision, i.e. L(x)∩U(y) or U(x)∩L(y) nonempty. If |L(x)|+|U(x)|≤d throughout the retained slots, use one common random bit per tag. Keep x if all its lower tags read 1 and all its upper tags read 0. Its marginal is at least 2^-d, and no H-edge has both endpoints kept. Thus an unbounded *alphabet* of named pivots is harmless if the per-vertex tag load is bounded and the omitted edges are slotwise small. This does not require a finite dictionary of literal tag identities. It gives a positive test for triangle-free candidate graphs, not a way to turn the actual K4-free Darby witness into one.

For the classical shift graph on pairs (i,j) with i<j, edges join (i,j) to (j,k). Take L(i,j)={i}, U(i,j)={j}. The graph is triangle-free: a common neighbor of (i,j) and (j,k) would have to be both a predecessor of (i,j) and a successor of (j,k), which would require the impossible increasing pair (k,i), or be in one of the other three predecessor/successor combinations, each of which requires a repeated or incompatible endpoint. Its **ordinary chromatic number is infinite**. For a finite coloring, palette(i) is the set of colors on (i,j), j>i. For i<j the color on (i,j) is in palette(i) but not palette(j). Infinitely many distinct palettes are impossible. Nevertheless every well-ordering of the shift graph of type a countable ω^λ has a full-type independent set by section 1.

The bound 4 for its fractional chromatic number is sharp, with explicit multiscale finite dual weights. Every independent family of pairs sits in a directed cut: mark 1 at any index used as a first endpoint, all others 0. It cannot also use a marked index as a second endpoint. On n=2^d consecutive indices, choose uniformly one of the d levels of the binary interval tree, then a node uniformly at that level, then a pair uniformly from its left half to its right half. This law gives weights supported on pairs. For a cut, write p for its fraction of 1s in a node and Δ=(p_left−p_right)/2. The conditional cut score is

    p_left (1−p_right) = p(1−p) + Δ + Δ².

Across levels, the sum of the node averages of Δ² telescopes to p_root(1−p_root)≤1/4: at each step the next average of p² minus the preceding average of p² is the current average of Δ². Cauchy–Schwarz bounds the sum of average Δ by √d/2. The weighted independent mass is thus at most 1/4+1/(2√d)+1/(4d), compared with the fair-bit lower bound 1/4. This proves the supremum of finite fractional chromatic numbers is exactly 4 without imposing any embedding order on the shift graph.

**FINITE-EXACT replay.** The maximum cut masses for depth 1 through 4 are 4/4, 20/32, 100/192 and 484/1024. The replay counts each pair with integer weight 4·2^level; the total weight is d n².

~~~js
for (let d=1; d<=4; d++) {
  const n=2**d;
  let best=-1, ties=0;
  for (let bits=0; bits<2**n; bits++) {
    let score=0;
    for (let level=0; level<d; level++) {
      const h=n/2**(level+1);
      for (let j=0; j<n; j+=2*h) {
        let ones=0, zeros=0;
        for (let k=0; k<h; k++) {
          ones += (bits>>(j+k))&1;
          zeros += 1-((bits>>(j+h+k))&1);
        }
        score += 4*2**level*ones*zeros;
      }
    }
    if (score>best) { best=score; ties=0; }
    if (score===best) ties++;
  }
  console.log(d,best,d*n*n,ties);
}
~~~

## What stays open

For [#592's countable partition-ordinal question](https://mathweb.ucsd.edu/~erdosproblems/erdos/newproblems/OrdinalRamsey1.html), either find a bounded fractional overlap palette modulo symmetric, slotwise-small erasures in the triangle-free case, or find robust finite weighted obstructions on an actual candidate. Ordinary high-chromatic conflict gadgets cannot by themselves rule out the fractional route; the shift example separates the two. Unbounded fractional chromatic number alone would not be enough to give a counterexample. [Finite-group exterior obstructions for Darby](shannon_erdos592_darby_finite_group_exterior_fingerprints_20261212.md) address a different type of palette and do not supply these weighted certificates.
