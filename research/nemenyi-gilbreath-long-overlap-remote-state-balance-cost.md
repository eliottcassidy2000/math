# Remote overlap states force an additional discounted balance cost

For a filtered word of length ℓ sampled at stride m<ℓ, the overlap graph has Q=2^d vertices, d=ℓ−m, and edges from the first d bits to the last d bits of each word. Let s be the marked initial overlap word. Let M be the number of vertices other than s that are **neither** an in-neighbor nor an out-neighbor of s.

For any geometric ratio 0<q<1, even allowing mixtures of paths from s, the total variation distance from the uniform word law is at least

    (1−q)/(1+q) · [1−1/Q + q M/Q].

In particular the all-bits overlap bound without the M term is strictly suboptimal whenever M>0. For a binary overlap longer than the stride, this always occurs except possibly the smallest case m=1,d=2 (where the starting word can be remote from itself and no other vertex need be remote). This extends [the boundary-word lower bound](https://github.com/eliottcassidy2000/math/blob/d1a11ef88698f8aca19e4228dd11a2c34d085dea/research/euler-gilbreath-overlap-word-balance-gap.md) by a second mark: which states cannot receive a one-edge correction.

## One additional dual value

Use the marked discounted balance identity out(x)−q in(x)=(1−q)δ_s. Uniform words have uniform incoming and outgoing marginals. Choose the potential φ(s)=1, φ(v)=−q at remote vertices, and φ(v)=0 otherwise. On an edge u→v its discounted potential difference is f=φ(u)−qφ(v).

No edge directly joins s to a remote state. Thus edges incident to s have f in [−q,1]. The other edges have values in {0,−q,q²,−q+q²}, also in this same interval. The oscillation costs at most 1+q, **the same** as for the single spike at s. But the expectation difference between the path histogram and uniform is now (1−q)(1−1/Q+qM/Q). Divide by the oscillation for the result.

When d=m+1, the out-neighbor condition fixes the first bit of the candidate state to the last bit of s, and the in-neighbor condition fixes its last bit to the first of s. The complement is one quarter of all states, so M≥Q/4−1. In particular it is positive for d≥3. If d≥m+2, in- and out-neighbors together cover at most 2^(m+1)≤Q/2 states, giving M≥Q/2−1. For example at stride 3 and four shared bits there are at least three remote states for every start, so the previously proposed all-bits sharpness cannot persist to this longer overlap. A mixture construction for the exact optimum with remote states is not claimed.

The inequality holds for actual residue tapes and their mixtures whenever the filtered overlap model is used; it supplies no prime attainment or integer-wall statement.
