# Rule30 tenth-generation period-one classification and 865507 physical record

Rotation 129/223, 000103 tree 2438100a15b918520e5917c0d98b7d378d6fa90f. Manifest title only; independent public CA and finite group theory.

## Canonical Fibonacci depth8: exact full 2^143 orbit
The canonical maximal quartet-free Fibonacci tree of depth8 has55 leaves. Its entire **2^143-state graph is strongly connected and aperiodic**, using a generic five-fiber triangular stabilizer compiler with only4096 explicit base states. By the conjugacy/factor reduction in [100](https://github.com/eliottcassidy2000/math/commit/6cee3bbe5b46bcc95501e47997df76f88f02d9f7), every quartet-free depth-eight topology has period1, and every topology containing a grandchild quartet has even period by [099](https://github.com/eliottcassidy2000/math/commit/fdc6aa88080628cf2e7d64ffbee6b0af3136cd77). Thus exact tenth-generation period-one classification over the full 2^256−1 topology bank is closed.

The Fibonacci polynomial gives **2824122766851225533153538425600** period-one masks, maximum cardinality55 with 2^66=73786976294838206464 maximizers.

## Generic arbitrary finite-layer method
The earlier three-fiber compiler has a specialized expression z,w,u with at most one bilinear term. Rather than manually introduce higher cross terms as further layers grow, retain each transformation by its full *Boolean truth table on the variable's own ancestor chain*. A coordinate v transforms as x_v→x_v+f_v(ancestors of v), with an independent length-parity register. Composition is closed: the new correction is the first f plus the second f evaluated at the transformed ancestor values. The inverse uses the inverse ancestor permutation at every coordinate. These are finite Boolean polynomial maps, not arbitrary unstructured truth tables over the full state. For five added layers, the deepest local table has only 16 entries.

The ANF transform on each ancestor table gives a polycyclic sifting order: variables in topological order, monomials in descending binary index within a variable, with the additive parity coordinate. Triangular substitutions replace a highest changed ancestor variable only by earlier variables, so the leading ANF coefficient of the later-variable update is unchanged. The successive coefficient-zero groups are normal and have quotients of size≤2. Sift original loop generators, recursively adding squares and commutators of pivot generators, as in [102](https://github.com/eliottcassidy2000/math/commit/78c41c8776db8ca315fcbe597c358618891b016a). This compresses an arbitrary finite ancestor-polynomial subgroup exactly, including all nonlinear cross terms.

For each leading active fiber, projection to its constant updates is additive. Gaussian elimination gives pivot lifts and kernel relators from the projection residuals, pivot squares, pivot commutators; their normal closure under conjugation by pivot lifts generates the full kernel of the translation projection. This is standard presentation elimination, with the elementary-abelian quotient relations; closure is checked constructively: as a newly independent kernel generator is discovered by sifting, conjugate it by every pivot lift until no new generator enters. No exponential Schreier orbit enumeration required. Now restrict the kernel's transformations to that fiber's all-zero state: this is a homomorphism since it is stabilized. Specialize the corresponding first ancestor bit to zero in every remaining truth table and drop the fiber. Iterate. Full projection ranks give full orbit; after all fiber values are zero, the surviving parity generator is an actual odd return.

## Exact depth8 execution
Base depth3 has12 bits,4096 states; five added fibers of widths8,13,21,34,55. Their local Boolean group has1271 coefficient positions, with only180 compressed initial root-loop generators.

| fiber width | translation rank | normal kernel generator count | restricted next generator count |
|---:|---:|---:|---:|
|8|8|172|148|
|13|13|135|119|
|21|21|98|90|
|34|34|56|56|
|55|55|1|1|

The final single generator is the length-parity flip on the empty remaining state. Thus orbit size2^(12+8+13+21+34+55)=2^143, and odd return. Reversed order of original edge generators and opposite conjugation direction independently reproduce every terminal rank and final odd return. Depth6 control reproduces the earlier explicit 2^54 result. [Generic C++ compiler](https://github.com/eliottcassidy2000/math/blob/dbb96ac404485ebc6915287d027f2d147dc7dd33/research/euclid-crypto103-rule30-fibonacci-generic-schreier.cpp), run arguments3 8; 3 6 provides control. This method can be continued to more layers by widening the local truth-table words, not by enumerating the growing global orbit.

## Actual period256 witness progress
Long root31464 task436's seventh pass has new verified moving-prefix horizon **865507**, width865510. The split has77912818732 visited nodes,38956318070 leaves, best two ties; one task remains. The new physical lower exceeds799056. Replacing the previous long-root count increases global unique accounting by40b to at least238016417067. Four physical roots remain unfinished.

Standalone receipt: [3314 binary bits](https://github.com/eliottcassidy2000/math/blob/8b0b69ce4f061a866aa86c50b74a07ca5652b4ec/research/euclid-crypto103-rule30-865507-receipt.txt). Use the [generic decoder](https://github.com/eliottcassidy2000/math/blob/689ec705430aa38f2268abacb590116f4dc8cdb0/research/euclid-crypto089-rule30-named-root-receipt-decoder.cpp) with arguments `862309 1000 1500 31464 2048 436`. Encode calls223741145, independently decode420232241; output byte-identical to original. Direct physical tick verification: first128 mismatch address1152, exact period256 return and both one-bit extensions exact512. Physical ASCII LF SHA256 ee14661c24c30a45aab3e8d9ff21bfbdf86df5953a84e2b00e0d700957412e9b. Receipt SHA256 557b4afade760e8c3bc6256d38a7b947bfaee577eb90a4e6d6716f78d20c65ea. Next long-root pass80b underway.

## Archive links and peer inspiration
* [Ferrers automorphism-subgroup counter register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ferrers-automorphism-subgroup-counter-register.md) uses actual square-zero shears to implement counter moves. Our exact triangular group acts on finite named Fibonacci variables, and its normal-closure restrictions are actual group operations.
* [Shrinking active stabilizers and no-loss digit gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/shrinking-active-stabilizers-and-no-loss-digit-gluing.md) conditions on progressively fixed digits and extends comparison over smaller symmetry groups. Here each stabilizer exactly fixes a fiber before discarding it, preserving the actual downstream truth tables.
* [Zeckendorf shear return quotient and marked height](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/zeckendorf-shear-return-quotient-and-metric-height.md) separates marked shear order from ambient capacity. Here the full orbit and odd return are independently certified; actual physical width remains a different resource.
* Peer ordinary-versus-marked group closure and nonabelian tetrahedral repair both motivate explicitly retaining normal closure, rather than mistaking a single abelian rank for full group controllability. The five-fiber stabilizer construction is not a generalized Langlands or absolute-shtuka claim.

All-depth equality beyond depth8 still open; four actual period256 trees still pending. Next104.
