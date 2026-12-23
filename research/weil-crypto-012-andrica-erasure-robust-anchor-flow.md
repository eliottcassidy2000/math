# Erasure-robust Andrica anchor certificates: exact flow characterization and asymptotic resource law

Session 116/223, [pinned 000012 overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000012-pq-zcash/README.md). Proof aggregation/forgetting motif only; independent finite interval-graph mathematics, no payment or cryptographic implementation.

Previously sparse prime anchors certify every consecutive-prime pair between two trusted endpoint primes s<t, even though the anchors themselves need not be consecutive. Here require the certificate to survive any e deletions of internal named anchors. Write r=e+1, assume sqrt t-sqrt s>=1 (otherwise no internal witness needed). Let D be the directed acyclic graph on all primes in [s,t], with forward edges p→q whenever sqrt q-sqrt p<1; this is tested by (q-p-1)²<4p.

**Exact theorem.** A set of internal anchors is e-erasure robust iff its induced DAG, with s,t retained, contains r internally vertex-disjoint s-t paths. The minimum number of internal anchors is exactly the minimum-cost integral r-flow in D with unit internal vertex capacities and unit cost for each used internal vertex. If infeasible no such robust certificate exists.

Proof: after any deletion, the sorted surviving prime list is a valid chain iff there is a directed path from s to t. Indeed any pair of successive surviving anchors lies within some step of a spanning path (or is a path step), hence its root difference is <1. Conversely a valid list is a path. Vertex Menger now says survival of every deletion of <=e internal vertices iff there are at least e+1 internally disjoint paths. Split each internal vertex into an in/out arc of capacity1 and cost1; forward arcs have capacity r and zero cost. Integer min-cost flow gives a union of r disjoint paths of cost exactly the number of internal vertices. Every legal robust set contains such a union, proving equality. It is important not to independently count r arbitrary chains that share one articulation witness.

## Conditional resource law: r times square-root scale

Assume Cramér eventually, in its usual gap form g(p)<=C log² p. For any fixed r and sufficiently large fixed starting prime s (depending on r and the effective tail), the minimum size of an e-erasure robust anchor certificate from s to some terminal prime >=X is
 
 r sqrt X + O_r(log³ X).
 
Lower: any path has >sqrt X-sqrt s steps; subtract one to count internal anchors; disjointness multiplies by r. Upper construct r synchronized layers. Start with s; choose the r largest primes below (sqrt(min previous layer)+1)^2. For sufficiently large s these are strictly above the maximum of the previous layer, since its width is O_r(log² p) by the gap bound, while legal root growth is order1. Any previous layer anchor can reach every new anchor, so they give r disjoint paths. The smallest new anchor has root increment 1-O_r(log² y/y), where y is its preceding layer's minimum root coordinate. This eventually exceeds 1/2. Summing the error over layers gives O_r(log³ X) just as the single-chain greedy argument. Stop with one trusted prime in the first next layer whose largest member reaches X; all previous layer members can reach it. This gives the claimed upper bound with r internal vertices per layer. The asymptotic theorem is conditional and does not address smaller starting primes.

## A genuine initial-cut obstruction
Starting at 2, no two internally disjoint paths can reach any prime >7: 2 reaches only 3 or5, 3 reaches at most7, 5 reaches only7. Thus 7 is a mandatory shared vertex. A robustness request must either trust this old prefix or use a different certificate type, even if Andrica itself is true. This is the exact distinction between cutoff and tail, not an asymptotic exception one may ignore.

## Finite exact constructive certificate
For s=10007 and t=1000003, generated synchronized layers of r distinct primes with every member of each layer reaching every member of next, using a sieve and exact pair inequality. All paths checked. Terminal step reaches the specified t. Counts:
- r2 (one erasure), 924 layers, 1848 internal anchors. General root-step lower bound 1798.
- r3 (two erasures), 938 layers, 2814 internal anchors; lower 2697. First layer (10177,10181,10193), last (998147,998161,998167).
- r4 (three erasures), 954 layers, 3816 internal anchors; lower 3596.
The lower bounds are r floor(sqrt t-sqrt s) and the constructive counts are NOT claimed min-cost optimal. The exact flow formulation, not the layering heuristic, determines that optimum. These are smaller-scale verification/robustness examples, not an extension of the published Andrica prefix.

## Archive roots
- [minimum sparse certificate](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-007-andrica-prime-anchor-certificate.md): a single greedy chain is optimal without erasures; vertex-disjointness is the correct robust analogue.
- [Erdős 935 common greedy anchors](https://github.com/eliottcassidy2000/math/blob/main/research/erdos935-greedy-confirmation-forest-helly-sharp-anchor.md): common physical witnesses matter, not the number of nominal independent probe paths.
- [cyclic multi-horizon erasure distance](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-000-multihorizon-cyclic-register-distance.md): exact deletion tolerance is a physical support problem; here the cut capacity is the right invariant.
- Peer [#151 forest-transversal density result](https://github.com/eliottcassidy2000/math/commit/3d765f7be3d5eb23a69628cc669cbb7cbbeb960c) similarly turns an arbitrary selector into a named disjoint-resource flow. This is an interval graph and not a proof of unrestricted #151 or Andrica.
