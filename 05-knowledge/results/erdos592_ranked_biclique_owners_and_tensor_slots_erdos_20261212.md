# Erdős #592: a ranked biclique obstruction in every full-order layout

**PROVED necessary condition for a negative witness. The prize problem remains open.** A counterexample at α=ω^(ω³) must contain complete bipartite graphs with any prescribed finite left size and any prescribed right order type below α. More strongly, these cannot be confined to a sparse set of right-hand slots in **any** full-order layout. The left side may vary with the slot. This does not produce one biclique with infinite left side or right side of order type α.

This is a rank-local version of the older [Erdős–Hajnal–Milner biclique alternative reported by Erdős](https://users.renyi.hu/~p_erdos/1975-33.pdf#page=1), whose right-hand side is described by infinite cardinality. Here we prove the specific ordinal order and its localization by reducing it to a bounded-outdegree graph of slot owners. It also extends the [iterated-slot fusion](erdos592_iterated_slot_fusion_absorbed_exponent_erdos_20261212.md) from control on every boundary vertex individually to a cap on how many vertices can rule a slot out.

## The general owner lemma

Let X have countable type α=ω^λ. Take successive disjoint nonempty slots S_i for i<α inside X. On each S_i choose a proper ideal I_i of its subsets, closed downwards and under finite unions. Extend the dual filter to an ultrafilter U_i. Call v∈X∖S_i an *owner* of slot i if N(v)∩S_i is in U_i. The definition applies even when numerous vertices have individually large neighborhoods in the slot: the filter only retains mutually compatible large traces.

**Lemma.** If the set of slots with at most k owners has order type α for some fixed finite k, then G[X] has an independent set of type α with one point from each of an ordered subfamily of those slots.

On the slots with at most k owners, put an arc i→j if slot j contains an owner of i. The outdegree is at most k, so every finite subgraph of its undirected support has at most k times as many edges as vertices, and has a vertex of degree at most 2k. Every finite subgraph is therefore (2k+1)-colorable, and compactness gives a coloring of the countable support (equivalently, use König's lemma on finite prefix colorings). Some color class has type α: a finite union of smaller types has smaller type by the natural-sum upper bound. Within this class, no slot contains an owner of another. Enumerate the class by natural numbers, independently of its given order. When selecting one point from S_i, each previously selected vertex is not an owner, so its nonneighbors in S_i lie in U_i. Their finite intersection is nonempty. Read the resulting independent set in the given order; it has type α. No triangle-free assumption is used in the lemma.

## Order, not just cardinality

Take α=ω^(ω³). For any η<ω³, let σ=ω^η. The equality σ·α=α lets one split any copy X of type α into α successive slots of type σ. Use I_i consisting of subsets with order type <σ; it is a proper ideal because σ is a power of ω.

If k+1 distinct vertices own i then their common neighborhood in S_i lies in U_i, so it has order type σ. In particular:

- If every s distinct vertices in G[X] have common neighborhood of order type <σ, where s≥1 is fixed, there is a full independent set. Indeed every slot has at most s−1 owners.
- In any graph G[X] with no full independent set, for any such layout and each fixed s, the indices of slots that **do not** contain a right side of type σ with s common neighbors outside the slot have order type <α. Otherwise those slots alone would give s−1 or fewer owners and a full independent transversal. The complementary good indices have full order type.
- If G is triangle-free, each of the two sides of the biclique is already independent (assuming both sides nonempty), since an edge inside either side would close a triangle with any vertex on the other. Since σ is arbitrary below α and the conclusions hold in every full-type X, this provides ranked tests of a purported negative witness, not just a search for finite K_(s,t).

This still applies if pairwise common neighborhoods are infinite as sets but bounded in order type. For instance one may place countably infinite bipartite components on consecutive intervals of type ω·2; this violates a finite-cardinality codegree bound but fits a strict ω² rank bound. Neither this example nor the lemma bounds the triangle edge-coloring number of Schipperus's graph.

## Keep an inner slot structure as well

Let a macro-slot have τ successive inner slots, each of type σ, with τ and σ powers of ω. Declare a subset small in the macro-slot if its set of inner indices where it has full type σ has order type <τ. This is again a proper ideal: if a union of finitely many traces is full in an inner slot, at least one of the traces is full there, and a finite union of small index sets is small. The owner lemma now forces, in all but a set of macro-slot indices of type <α, a common neighborhood of s exterior vertices which has **full order σ in full-order τ many named inner slots**. This is stronger than just finding a right set of the same total order type somewhere in the macro-slot; for example one point in each slot already has the total type when the slot-index exponent absorbs the inner exponent. For σ=ω^η and τ=ω^δ with η,δ<ω³, the macro-slot exponent η+δ remains <ω³, so α such slots still fit.

The same construction can keep any fixed finite number of these nested choices by iterating the ideal. The hostile case to check next is whether the boundary rectangles of the actual [Darby marked-word witness](ramanujan_erdos592_darby_nested_center_palette_barrier_20261212.md) can be confined to small inner slots on a full-type subhost. That would obstruct that witness or permit fusion in a known triangle-free subgraph. Conversely constructing all the required bicliques is necessary for a negative solution, but cannot by itself refute #592.
