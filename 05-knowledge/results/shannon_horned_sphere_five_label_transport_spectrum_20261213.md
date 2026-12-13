# Exact five-label transport profiles from transitive to maximally cyclic

In the [horned-sphere transport theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/ae6f198ed0371a0c5143f24a2ea1412b1df31649), the exterior acts through A₅ on an orbit of labeled five-vertex tournaments. Within the orbit every structural statistic is identical. How many *distinct board states* must the transport use at a given directed-triangle count c?

The exact minima are:
    cyclic triangles c     0   1   2   3   4   5
    minimum board states   60  20  60  60  20  12

A nontrivial action of A₅ on a relabeling orbit is faithful by simplicity. The stabilizer is Aut(T), all of whose elements are even because it has odd order. Its order is 1, 3, or 5: the only other candidate dividing 60 is 15, but a group of order 15 is cyclic by the Sylow theorems and A₅ has no element of order 15. The number of states is therefore 60, 20, or 12.

An order-five symmetry is vertex-transitive, hence regular. In any five-vertex tournament the transitive triangle count equals Σ_v binom(d⁺(v),2), since each transitive triangle has one source. A regular one has five cyclic triples, the maximum by convexity. The standard cyclic order-five tournament (outgoing jumps 1 and 2) attains stabilizer order five.

An order-three symmetry rotates a cyclic triangle and fixes the two other vertices. Each fixed vertex sees all of the rotating triangle in the same direction. A second cyclic triple can only use both fixed vertices and one rotating vertex; hence cyclic triangle count is either 1 or 4, with the latter attained by a directed 3-cycle whose one vertex has been replaced by the rotating triangle. For c=1, conversely, each outside vertex must be uniform to the unique cyclic triple: a nontrivial split of a directed 3-cycle includes a forward arc from the outside vertex's out-set to its in-set and would make another directed triangle. So rotation of the cyclic triple is an automorphism. For c=0,2,3 neither order 3 nor order 5 can occur. Boards with c=2 and c=3 exist, e.g. on labels 0,…,4 by starting from all arcs high→low then reversing 03 for c=2 or 04 for c=3: the reversed arc gives a cyclic triple with each interior label between its ends. This proves the table.

The 12 most cyclic states are the even relabelings of **one** tournament, not the 12 isomorphism classes of all tournaments on five vertices. They give the same faithful transport signal as 60 transitive states. The nonmonotone spectrum concerns the number of volatile labels/boards required at a fixed c, not different exterior fundamental groups.
