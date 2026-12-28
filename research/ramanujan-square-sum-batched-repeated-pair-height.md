# Batched square-sum label extension with repeated two-neighbor sets

A finite independent layer of m new sites with at most two named old neighbors can be attached inducedly while scaling all old labels by one common square. Let B bound the old distinct positive integral labels, and let mu be the largest multiplicity of a two-neighbor set in the new layer (put mu>=1). There is an explicit extension with largest label
[
B'\le (B+m+2)^4\exp(O(\mu))\,\mathrm{poly}(\mu).
]
In particular for any constant number of independent 2-neighbor layers the height is exp(O(n)) in the total number of vertices n, even with unbounded repeated neighbor pairs; for bounded mu the height is polynomial. The previously shared no-repeated-pair quartic batch is a special case. This generalizes the batch argument to K_{2,m} and to arbitrary mixed zero-, one- and two-neighbor batches. No matching lower bound is asserted.

## A single common denominator
First multiply old labels by 4, so all are even. Denote these scaled labels by c. For a new vertex with two actual neighbors a,b use that unordered pair. With one neighbor a, choose an individual distinct negative even virtual partner b; with no neighbors use a=b equal to an individual distinct negative even virtual label. These virtual sites are not part of the graph. All pairs are unique except for actual repeated two-neighbor sets. Choose different odd integers t=1,3,...,2mu−1 within repetitions of the same pair. Reuse t across different pairs. Write T=2mu−1, L=lcm(1,3,...,T), and M bounding the absolute values of all actual and virtual labels (M=O(B+m)). Choose the common odd H=4(M+1)L T^2+1.

Multiply old labels c by 4H^2 L^2. For the vertex carrying (a,b,t), put
[
X=H^4(L/t)^2-2(a+b)H^2L^2+(a-b)^2L^2t^2.
]
The exact old-to-new sum is
[
X+4H^2L^2c=[H^2L/t+(2c-a-b)Lt]^2-4(c-a)(c-b)L^2t^2.
]
For c equal to a or b this is a square. For any other actual c the offset is a nonzero integer of magnitude <=16 M^2L^2T^2 (all absolute values <=M). The square root in brackets is positive and exceeds H^2 L/T−4MLT; its adjacent square gaps exceed that offset because H^2>=16(M+1)^2L^2T^4. Thus there is no unwanted old contact, including virtual negative choices.

All H,L,t odd and a,b even imply X=1 mod4, hence no new-new edge (sum 2 mod4). The new labels are positive and larger than all scaled old labels by the same large H bound. Distinctness: for distinct t the leading term gap is >=H^4L^2/T^4 and dominates all lower terms. For equal t, first compare the distinct sums a+b: the coefficient gap 2H^2L^2 exceeds the possible squared-difference term. If those sums agree, distinct unordered pairs have distinct squared differences. No copies with both parameters equal occur. Scaling all old labels by a square preserves every old edge and nonedge.

L<=lcm(1,...,T)=exp(O(T)): for positive N, lcm(1,...,N) divides lcm(1,...,ceil(N/2))*binom(N,floor(N/2)), because each prime power strictly above ceil(N/2) contributes one new p factor to the binomial. Iteration bounds log L=O(T). The displayed X and scale are O((M+1)^4 L^6 T^8), which proves the claimed height. Repeating for a fixed number of layers multiplies the exponent by only a constant.

## Application and checks
The optimal root-gradient carriers of [the all-distance theorem](https://github.com/eliottcassidy2000/math/commit/16d797bcf6f6dd7cbe07f066ec0b1a33340b5836) have a constant-layer structure. Start with the roots as independent sites (labels 1 mod4). After deleting them, every private subdivision interior belongs to a forest, and the only branching nonroot is the shared fork. Color each forest in two independent batches with the fork in the first; it then has at most one earlier root neighbor, and all other vertices have degree two. There are at most two earlier neighbors per addition. Repeated actual two-neighbor pairs are absent except r=d=2, where their multiplicity is bounded by two. Thus the polynomial label height in the optimum family needs neither unique pairs nor a special r=d=2 workaround; two quartic batches give O(n^16). This does not match the compact 33 and 245 carriers or prove lower height optimality.

Exact tests on 12 batches of sizes 1,2,5,10,20,50: (i) every new site shares the same pair of old neighbors; (ii) mixed zero/one/two-neighbor groups. All old-new and new-new sums and all distinctness conditions checked. For example the 50-duplicate batch has 262-digit largest label; the mixed size-50 batch has 99 digits. The proof, not these cases, supplies unbounded coverage.

## Typed bridges
[Square-sum endpoints](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md) separates a named subdivision from arithmetic contacts. [Root-gradient metric/cut price](https://github.com/eliottcassidy2000/abstract-structures/commit/4acfbf8589a5da06ab5e9f47a1063d32e03dd087) requires both root metrics and cuts; the induced realization preserves them. [The concrete distance-five optimum](https://github.com/eliottcassidy2000/each-problem/commit/f3f56ffa5cefd6ba12a9273bf5590cac989e6d55) is a far smaller explicit integer witness, not obtained by this bound. The actual modular nonedge guard is independent of the common denominator; multiplicity of identical earlier neighbor pairs is the only extra exponential cost in this construction.
