# Tournament current, optimal information, and the Gilbreath parity sidecar

The [prime-ending circulation calculation](https://github.com/eliottcassidy2000/math/blob/bc7564f44ee800d3c44c5dc59427fa058400c9c3/05-knowledge/results/prime_endings_circulation_wheel_ghost_parity_20261209.md) separates the three conserved currents of four endings from their marginal counts. The [shared-prefix entropy theorem](https://github.com/eliottcassidy2000/math/blob/67ae306010385a1af4d231045e1b03bc13b58b52/research/ulam-finite-torsion-common-prefix-subgroup-polygon.md) now gives an exact information rate for the whole current. A separate exact construction prices the missing Gilbreath parity sidecar, even if the observer keeps **all directed transition counts**, not just their differences.

## Conserved flows have an exact common-report information rate

Orient the edges of K_v arbitrarily for coordinates. Over R=Z/M, a conserved flow J lies in the kernel of the incidence map. Put e=v(v−1)/2 and r=(v−1)(v−2)/2. Coordinates outside any spanning tree identify this group with R^r: assign those values freely, then solve tree divergences by removing leaves. No denominator appears, even over a prime power. A more general subset of coordinates has rank |S|−c(K_v\S)+1, with no extra residue obstruction: a demand from the prescribed edges can be balanced on each component of the complement exactly when it sums to zero on that component; every permitted demand is then solved on a spanning tree of the component.

For n independent uniform conserved flows, let A_e be the n-symbol read of edge e. Any common report B satisfies

    Σ_e I(A_e;B) ≤ (e/r) H(B) = [v/(v−2)] H(B).

Indeed outside every spanning tree these rows are independent, so their individual mutual informations sum to at most H(B). Average over spanning trees. By edge symmetry each coordinate is off-tree with probability r/e. The bound is sharp: reveal the entire current on a fraction of replicas and nothing on the rest (integer-replica rounding only). For equal entropy H(B)=n log M, the minimal total common-prefix replacement distance is therefore 2n log M·(e−e/r). On four endings this is **8 n log M**, not the independent-six-edge value. It holds even against nonlinear reports. In the three free coordinates obtained by anchoring one ending, the six mod-2 edge readings are the three coordinate bits and their three pairwise XORs.

The sign statement itself is deterministic and inherited: whenever every edge current is nonzero, the orientation is strong. A source component of the condensation would send positive net flow across its boundary. In particular the four-ending sign tournament must be the five-Hamilton-path type counted in the cited archive, independent of any claim about the frequency of prime endings. Neither that type nor the closed-flow group tells which specific gaps occur.

## A finite randomized word model has a quantitative entropy deficit

This section is an iid **comparison** model, not a theorem on the primes. Take v labels, draw successive labels independently uniformly, and close the word with one transition back to the initial label. Choose reference vertex 0 and use the nonreference edges as the r free current coordinates modulo M. For a nontrivial character χ of R^r, pick a basis edge a→b on which χ=e^(2π i k/M) with k≠0 mod M.

The twisted one-step transition matrix has entry v^−1 χ(increment). In four steps from any label start, the paths “go to 0 and stay there” and “go to 0, then a,b,0” both end at 0, each with probability v^−4. Their phases differ by the chosen χ. The triangle inequality after combining those two terms yields the exact uniform row-norm estimate

    ||P_χ^4||_∞ ≤ 1−δ,     δ=2v^−4(1−cos(π/M)).

The final closing step only supplies a bounded phase depending on the final label and the initial one; it does not weaken the norm bound. If there are N random transitions before closure, Fourier inversion therefore gives the pointwise density bound against uniform current

    max_J P(J) / M^(−r) ≤ 1+(M^r−1)(1−δ)^floor(N/4).

This logarithm bounds the entropy deficit to plug into the nonuniform-report theorem. The sampler’s actual current approaches uniform on the whole flow group with an explicit finite threshold; merely assuming stationarity of each label would not have implied this.

There is also a direct second-moment check in a circular word of N≥3 independent labels: for skew edge weights f,g, let J(f) collect f around the word. Identify weights with vectors on the unoriented edge slots with the chosen coordinate signs, and write Df for their row sums. Then

    Cov(J(f),J(g))/N = (2/v²)( <f,g> − <Df,Dg>/v ).

Disjoint transitions use independent labels, each same-edge-time term contributes 2<vectors>/v², and each of the two adjacent-time terms contributes −<Df,Dg>/v³ by conditioning on the shared label. Thus the covariance is the orthogonal cycle-space projection scaled by 2/v² (D Dᵗ=vI minus the all-ones matrix). This connects the iid word directly to the earlier Gaussian circulation geometry, without saying that the same covariance holds for genuine consecutive primes.

## Exact optimal parity sidecar at fixed transition table

Use the actual arithmetic formula from the [Gilbreath two-rail parity gate](https://github.com/eliottcassidy2000/math/blob/bc7564f44ee800d3c44c5dc59427fa058400c9c3/research/gilbreath_prime_residue_gate_two_rails_20261214.md): if e_i=(p_i−1)/2 mod 2, the normalized odd-prime-gap row at depth d is (1+T)^(d+1)e mod 2. This formula also defines the analogous output on any formal word of the four ending labels. Two parity words with the same first d+1 bits and the same entire depth-d row must agree: the coefficient of the rightmost input in each equation is 1, so successive bits are uniquely reconstructed.

Fix a reference ending r and two distinct other endings a,b with opposite parity bits (choose r=1, a=3, b=9, for instance). Start with a fixed word ending at r and containing at least d+1 initial bits; then append k detours r→a→r and N−k detours r→b→r in arbitrary order. Optionally close with a fixed terminal directed walk, for example an Euler tour that realizes any fixed strictly positive strong tournament circulation. That extra walk can keep the overall sign tournament full and strong. Every word has exactly the same directed transition table, symbol counts, endpoints, and fixed initial bits. The part of its parity word reading the detour centers determines the choice of their order. Hence the family gives **exactly binom(N,k) distinct entire depth-d parity rows**, with that transition table and strong orientation held fixed. The same family works for every d below the length of the chosen fixed initial word minus one.

Therefore a sidecar that, together with the whole directed transition table, permits exact recovery of the parity row for these words needs at least ceil(log₂ binom(N,k)) bits in the worst case, and this is sufficient by ranking the set of detour slots of type a. At k≈N/2 this is N−O(log N) bits. This retains just the missing order, not the full edge stack. It proves that even a perfect tournament-flow read cannot replace the chronological Gilbreath marks. It does **not** assert that these prescribed formal residue words are realized by consecutive primes, or bound the size of the integer (as opposed to parity) corrections.

One useful next source question is whether positive Pascal correction sites can be priced by a *smaller marked order quotient* than the full depth-d row when the target is just one apex. Nothing about the finite circulation summary can answer that without a chronology hypothesis.

## Three varied archive connections

- [Prime-ending wheel and ghost parity](https://github.com/eliottcassidy2000/math/blob/bc7564f44ee800d3c44c5dc59427fa058400c9c3/05-knowledge/results/prime_endings_circulation_wheel_ghost_parity_20261209.md) gives the anchored A₃ chamber geometry; the entropy calculation reads its free flow coordinates rather than only chamber membership.
- [Gaussian circulation’s macroscopic cut profile](https://github.com/eliottcassidy2000/math/blob/bc7564f44ee800d3c44c5dc59427fa058400c9c3/05-knowledge/results/weil_gaussian_circulation_macroscopic_cut_profile_20261211.md) prices the almost-optimal vertex set as well as its score. Here the exact finite covariance explains where the cycle-space projection arises from successive labels.
- [Tournament metagraph random walks and coding](https://github.com/eliottcassidy2000/math/blob/bc7564f44ee800d3c44c5dc59427fa058400c9c3/04-computation/random_walk_coding_s268.py) studies transitions between isomorphism types. The present walk is on labelled endings and retained additive currents, so its state and stationarity are separate from that metagraph.
