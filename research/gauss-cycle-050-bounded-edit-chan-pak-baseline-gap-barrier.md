# Bounded-edit Chan–Pak baseline barrier via marked SCC gaps

Cycle 65/223, 000050 (source protocol excluded; manifest title only). The preceding [one-arc difference compiler](https://github.com/eliottcassidy2000/math/commit/f769afaec05ed5f2e386c0c79e84bc988c607650) realizes every even increment, but its baseline count varies. Can one freeze that baseline (say 23) and realize all larger odds by one or several flips? The following rules out that whole architecture and quantifies how much baseline growth is required.

## Theorem
Fix B≥1 and integer k≥0. Consider arbitrary-size tournaments T with H(T)≤B and all T' obtained by at most k arc reversals. Let S(B,k;X) be the number of distinct final H(T')≤X. For fixed B,k,
S(B,k;X)=O_(B,k)((1+log X)^max(0,floor(log_3 B)+2k−1)).
In particular an arbitrary fixed baseline and bounded edits cannot generate positive density, even with arbitrarily many otherwise unused vertices.

More uniformly,
log S(B,k;X) ≤ O((1+log B+k)^2+(1+log B+k)log(2+log X)).
Consequently for fixed k and any varying B(X) with log B=o(sqrt(log X)), these architectures give at most X^{o(1)} final Hamilton counts. In particular a positive-density bounded-edit construction needs baseline magnitude exp(Ω(sqrt(log X))) somewhere (up to constant factors in the exponent); polylogarithmic or sub-root-log-exponential baselines cannot suffice.

## Proof: preserve only SCC-active gaps
Decompose T into its unique ordered sequence of strong components. All arcs go forward between distinct components, so its Hamiltonian count is a product of component counts. By Rédei each nontrivial component has H≥3 (a nontrivial strong tournament has at least one cycle; also by the bound below). Thus there are at most r=floor(log_3 B) nontrivial components. [Busch's strong-tournament lower bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) gives H(U)≥5^((|U|−1)/3) on every nontrivial strong component U. Multiplying yields the bound on their total number of vertices
                         s≤r+3log_5 B.
Mark every vertex in those nontrivial components and every endpoint of a flipped arc (at most 2k more). Before flipping, the only remaining vertices are singleton SCCs, collected into transitive gaps between the ordered marked blocks/sites. There are at most r+2k−1 INTERNAL gaps; initial/final gaps cannot belong to any nontrivial SCC after flipping, since all flips involve marked vertices and their orientation to everything else stays uniformly forward/backward.

After flipping, each unmarked gap is still a transitive module: it has uniform orientation towards each outside vertex. If any member of such a module belongs to a nontrivial SCC also containing an outside vertex, the whole gap lies in that SCC. Indeed any path entering it from outside can replace its first inside vertex by any gap vertex, and any path leaving it can start from any gap vertex, by the module property. A nontrivial SCC lying entirely within a transitive gap is impossible. Hence either the entire gap is in a nontrivial SCC, or all its vertices are singleton SCCs. In the latter case delete the whole gap: the Hamiltonian count, a product over SCCs, remains exactly unchanged. In the former case H(T')≤X forces the gap length ≤1+3log_5 X by Busch. Thus there is always a representative of the final count with at most s+2k+(r+2k−1)_+·(1+3log_5 X) vertices and the SAME finite marked skeleton, with only the bounded gap lengths unknown. This is an exact positive gluing reduction, not a modular argument.

For fixed B,k there are only finitely many skeletons (original nontrivial components, order, marked endpoints, changed arcs) and at most (O(log X))^(r+2k−1) length choices. For a uniform bound the skeleton has O(1+log B+k) named sites and possible skeleton types/arc choices at most exp(O((1+log B+k)^2)); multiply by the length-choice product. This proves both claims. The theorem is symmetric under reversing the direction of the transformation if instead the low Hamiltonian count is the output.

## One-arc consequence and sharper structural form
For k=1, if the flipped arc is internal to an original strong component its effect is confined to a finite bounded-size core. If it is between two original components, only their interval can change from the old ordered decomposition. In particular with H(T)=1 (T transitive) there is at most ONE active gap, hence O(log X) possible resulting counts. This includes the usual single-back-edge Mersenne family. Therefore the linear even-difference theorem must use positive baseline structure whose count grows; trying to hide arbitrarily many useful bits in unused arcs of a fixed-count tournament cannot circumvent this obstruction. The next route is a joint coarse/fine baseline whose height grows in a controlled, target-dependent way.

## Archive bridges
- [Gluing classification for two Hamiltonian cycles](https://github.com/eliottcassidy2000/math/commit/adfde47cb409747b0786aa8ac7b8d7adf00e5116): a bounded count can force bounded core data even as order increases.
- [First creators and extension generation](https://github.com/eliottcassidy2000/math/commit/14487ef2089c3da95767fa02e6079847b1c2c558): distinguishes extension families from a true first-creator census.
- [October unused-arc legal path reconstruction](https://github.com/eliottcassidy2000/math/commit/4950589d056a64f8807774cf7da893dcafcd63a0): literal unused arcs and their component structure, here compressed into a finite marked carrier.
This is a bound for bounded edits of low-count baselines, not a statement that all large Hamilton values require exponentially large tournaments; Chan–Pak remains open.