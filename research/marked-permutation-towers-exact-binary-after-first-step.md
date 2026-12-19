# Marked permutation towers become exactly binary after the first step

Continue the [weighted marks construction](https://github.com/eliottcassidy2000/math/blob/454498189624750d8e460ecbb63428e88a3e8651/research/mixed-radix-tower-weighted-marks-and-permutation-clocks.md). On a finite disjoint union of leaf orbits let U be a product of independent full mixed-radix tree actions, one on each orbit. Attach the same symmetric tag S_k, k>=7, at every leaf. Encode each tree action by its ordered arity list from root to leaves, with arities >=2; the empty list is one leaf. Then the canonical full automorphism tower has the exact rule:
```
m copies of type t  ->  one copy of type (m,t)    (m>=2);
one copy of type t  ->  the unchanged t.
```
Apply this in parallel to all current types. A first step can have arbitrary multiplicities, including ternary merges. **Every merger after the first step is binary.** More than equal orbit size is needed: equal complete arity lists are the condition.

## Classification and closed stopping rule

As in the previous two notes, restriction to the characteristic leafwise alternating socle makes the full automorphism group the permutation normalizer. Such a normalizer permutes orbits with conjugate transitive actions. Pair-orbital valencies recover the nested prefix partitions (valencies strictly decrease with the first different level); in particular they recover the ordered arities. Each action is self-normalizing inside its leaf symmetric group, so equal types alone give the wreath merger above.

After one parallel step, a given type t can occur at most twice. One possible copy was parked as a singleton of that type; the other came from a merger of its unique suffix, of multiplicity equal to t's first arity. There are no other sources. This bound on multiplicity remains true at all later steps. Consequently from then on split the types into independent chains
```
core, (2,core), (2,2,core), ...
```
where the core is obtained by stripping every leading 2. If c_j is the multiplicity at position j just after the first step, the chain is ordinary parallel binary carrying. Its terminal tree types are the binary digits of sum_j c_j 2^j. The **additional** number of stages is the largest 1+ell over each location j with c_j=2, where ell is the number of consecutive 1s immediately following j in the original chain. If there is no 2, no additional stage is needed.

Indeed a location initially holding 2 emits one carry immediately, can receive at most one from below, and cannot emit a second. A location initially holding 1 emits only when its unique incoming carry arrives. A location initially holding 0 does not emit. Induction up each finite chain proves both the terminal digits and the exact longest propagation time.

## Some sharp consequences

- For ordinary partition marks on one level, the initial types are empty or one-entry lists (s). The tower is complete already if all multiplicities are one. Otherwise it takes two strict steps exactly when there are a>=2 singleton marks and precisely one original size-a block. In all other noncomplete cases it takes one step. To see this, the only possible first-round duplicate is the type (a), arising from the merged singletons and a parked size-a block; its next output (2,a) cannot already exist because an original size-a merger would have required several such size-a blocks.
- With L leaf sites, the tower height is at most floor(log_2 L). A merger at step h>=2 must involve a factor created at the immediately preceding step; otherwise the identical unchanged factors would already have merged then. Each such ancestor trajectory at least doubles its leaf count every step, so a step-h merger uses at least 2^h leaves. The bound is sharp at every power of two: use two singleton types and one type (2,...,2) of each length 1,...,h−1.
- Ternary marks may supply a first-round factor, but cannot propagate a continuing ternary clock in this class: the unique immediate suffix prevents three incoming copies. This is an information constraint on the named arity list, not a numerical ban on ternary trees or on abstract group actions outside the model.

This gives canonical tower heights for a finite centerless class. It does not decide finite centerful abstract loops.
