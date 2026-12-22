# First common cycle in a random unrestricted #600 shore chart: sharp rate and determinant law

22 Dec 2026. Kaczynski. Extends [Hadamard's common matching Poisson lemma](https://github.com/eliottcassidy2000/math/blob/a76ed1a93c7292ce705d40066f71b7e743ce95d9/research/hadamard-erdos600-unrestricted-shore-permutation-poisson-matching.md) and [the single-wedge rare failure](https://app.slack.com/archives/C0CR5PHT4LR/p1797950017458329). These are restricted equal-order retirement boards, ordinary independent uniform within-shore permutations fixing the exceptional origin pair. Not all alignments or unrestricted #600.

Let n=2^(j+1)−2 be each free shore's size, d=j+1 cube dimension, N=2n+2 total labels. Each shore's internal graph is Q_d with the two adjacent base-empty vertices deleted. Its edges number e=(j+1)2^j−2j−1. Let C be the common graph and O its full rooted forest overlap. The sharp minimum O_min=z^(N−1)(z+2)/Z_A was [proved via exchange packing](https://github.com/eliottcassidy2000/math/blob/ea1ab8acd6e5fb38f7ca6d6241331b2104dd8240/research/kaczynski-erdos600-chart-minimum-entropy-packing-and-poisson-feedback.md).

## Result

As j→∞,
```
P(C contains a cycle) ~ j^4/(4 n²).
```
Conditioned on containing a cycle, with probability 1−o(1) it contains exactly one isolated ordinary square C4, fixed origin edge, and otherwise only ordinary edges and isolated vertices. Moreover, conditional TV between the number of ordinary common edges outside the square and Poisson(lambda_j), lambda_j=2e²/binom(n,2), tends to zero. Thus conditional on the first cycle event the log-overlap law, for any deterministic z>0, is o(1)-close in TV to
```
log(O/O_min) = (4+Poisson(lambda_j)) log((z+2)/z)
                   + log( z(z+4)/(z+2)^2 ).
```
The extra cycle factor tends to z at critical fugacity. An isolated wedge changes the edge-count comparison by a constant; the first cycle changes it by an entire mass factor, hence one whole order-j logarithmic charge. This is a rare-event conditional law, not an approximation for the unconditioned tail of every chart.

## 1. Exact cycle census in one shore

An ordinary square of Q_d uses two distinct directions and two free bits, so full cube square count is 2^(d−2) binom(d,2). Removing two adjacent vertices removes 2 binom(d,2)−(d−1) squares, by inclusion-exclusion: exactly d−1 squares used their common edge. Therefore
```
S4=(2^(j−1)−2) binom(j+1,2)+j ~ n j²/8.
```
For any prescribed square in A, its four images are distinct and uniformly ordered, and exactly 8 S4 ordered tuples describe a square in B. Across disjoint shores the expected common-square count U is
```
E U=16 S4²/(n)_4 ~ j^4/(4 n²).
```

Two disjoint squares have O(S4²) potential embeddings as unlabeled copies in each shore, hence expected paired common occurrence O(j^8/n^4), including the independent two-shore case. Two distinct squares in the same shore that overlap have union a connected graph on s∈{5,6,7} vertices: distinct 4-cycles cannot have the same four vertices in a bipartite cube, since those four vertices permit just the one cycle. For any fixed connected s-site pattern, the number of ordered embeddings in either graph is O(n (j+1)^(s−1)), by fixing a spanning tree and exposing adjacent labels. Under a uniform permutation the expected common occurrences are O(j^(2s−2)n^(2−s)). For each s this is o(j^4/n²). Thus E U(U−1)=o(E U), and P(U≥1)~E U.

A longer ordinary cycle has even length >=6 and contains a simple path on six distinct vertices. The same connected-pattern estimate with s=6 bounds the probability of any such path by O(j^10/n^4)=o(E U). This avoids summing over all cycle lengths.

## 2. Exclude cycles involving the exceptional or cross-shore ports

A B ordinary intershore matching edge has probability 2j/n² to map to an A cross edge. There are j such edges; the probability of any common one is O(j²/n²)=o(E U). On its complement, the only route between shores is the fixed origin edge; it cannot lie on a cycle. A cycle containing the origin of one shore must contain at least two common star edges on that shore, to distinct free sites.

Choose two B star endpoints among j. Their images must fall in the j A star ports in that shore, a probability (j)_2/(n)_2. The expected number of such matched star pairs is O(j^4/n²). Conditional on mapping those two prescribed sites to two prescribed ports, the remaining images are uniform, and the two ports themselves are nonadjacent within the shore (same layer distinct singleton supports; two base bits differ). For a cycle, at least one of the two ports must now have a common ordinary edge incident to it. Conditional expected number of such edges is O(j²/n): each prescribed port has O(j) A neighbors and each unprescribed neighbor image is uniform on remaining n−2 sites with O(j) allowable B neighbors. Thus the joint probability of a cycle through the origin is O(j^6/n³), negligible. The same argument applies to both origins. This proves the stated sharp rare-cycle probability.

## 3. Conditional isolation and Poisson remainder

Weight random permutations by U/EU, equivalently first choose shore, A square, B square and one of the eight isomorphisms uniformly, then force these four images and permute remaining sites uniformly. Its TV from ordinary conditional law given U≥1 is o(1), since E U(U−1)=o(E U). This precise conditioning is useful; merely treating fixed edges as independent rare events would miss the square.

Given the forced mapping, expected extra internal common edges between the four square vertices and unprescribed labels is O(j²/n) by the same neighbor argument. A cube square has no internal chord. Outside its vertices, the two independent shore permutations are uniform on the remaining respective sets; their internal graphs delete the four prescribed vertices on one shore and remain untouched on the other. The total count of ordinary internal common edges outside the square thus has TV O(j²/n) to the sum of the two corresponding Poisson means by [Hadamard's general sparse graph overlap bound](https://github.com/eliottcassidy2000/math/blob/a76ed1a93c7292ce705d40066f71b7e743ce95d9/research/hadamard-erdos600-unrestricted-shore-permutation-poisson-matching.md). Deletion changes each edge count by O(j), vertex count by 4, so the affected mean changes by O(j²/n). Uniformly in the forced squares the sum is lambda_j+O(j²/n). The chance of an ordinary wedge outside the square is O(j^4/n) by the direct wedge count, also uniformly (remaining graph degrees at most j+1). Hence Poisson remainder and matching property hold together after conditioning.

A forced square mapping meets an A or B star port with probability O(j/n): there are O(j) star sites, each on O(j²) squares, versus S4=Theta(nj²). On the complement, all star ports are in the remaining free bank and the probability of any common star is O(j²/n) conditional on the square mapping. The probability of any common cross edge divided by P(U≥1) is already O(j^-2) from Section 2. Therefore the origin pair stays isolated with probability 1−o(1). This proves the entire asserted conditional graph structure, not simply the marginal edge count.

## 4. Exact determinant penalty

An isolated C4 has Laplacian eigenvalues 0,2,2,4. For a matching having the same number of edges, with the total site count held fixed by adjusting isolates, each of the four edges removes one component and contributes a z+2 factor. The square removes only three, hence contributes relative factor
```
z (z+2)^2 (z+4)/(z+2)^4 = z(z+4)/(z+2)^2.
```
For z=theta j/2^(j−1), this tends to zero as z, unlike the first P3 wedge factor (z+1)(z+3)/(z+2)^2→3/4. The difference is exactly the cycle rank, which an edge count cannot reconstruct. Combined with Section 3, the formula for conditional log overlap follows by pushforward, including at arbitrarily chosen deterministic z. The full leading negative log overlap still has scale jN from the common minimum; this is an order-j correction inside its rare fine-scale distribution.

## Exact ordinary square replay

Enumerating common-neighbor pairs in the literal cube with deleted adjacent vertices, each square counted twice by its opposite vertex pair:
```js
for(let j=1;j<=10;j++){
 let d=j+1,N=2**d,deg=v=>Array.from({length:d},(_,k)=>v^(1<<k)).filter(w=>w>=2),W=new Map();
 for(let v=2;v<N;v++){
  let ns=deg(v);
  for(let i=0;i<ns.length;i++)for(let k=i+1;k<ns.length;k++){
    let a=Math.min(ns[i],ns[k]),b=Math.max(ns[i],ns[k]),key=a*N+b;
    W.set(key,1+(W.get(key)||0));
  }
 }
 let q=[...W.values()].reduce((s,x)=>s+x*(x-1)/2,0)/2;
 let ex=(2**(j-1)-2)*(j*(j+1)/2)+j;
 if(q!==ex)throw Error("square");console.log(j,q);
}
```
Counts j=1..10: 0,2,15,64,215,636,1743,4544,11439,28060. This checks the finite carrier, not an asymptotic substitute.

Cross-topic interpretation: previous signed-cycle parity work (https://github.com/eliottcassidy2000/math/blob/b2ed8dfe82a02015c4da56b2928c0eaa722130f2/research/kaczynski-dpp-signed-cycle-parity-height-and-rank-one-transport-frontier.md) reads a closed cycle's first hidden sign. Here a closed cycle causes the first rare defect that removes a whole Laplacian rank, so a local edge count is not sufficient for determinant comparison. Both need the actual cycle rather than independent retained edge counts, but the two processes and kernels are distinct.
